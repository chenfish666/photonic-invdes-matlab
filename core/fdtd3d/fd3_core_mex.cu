// fd3_core_mex.cu  3D Yee FDTD kernel as a CUDA MEX (backend 'mex'), single precision.
// Compiled with mexcuda by fd3_buildCoreMex.m.
//
// Same update equations, grid and time convention as fd3_coreRef.m. Implementation:
//   - non-periodic axes only (cfg.per must be all zero);
//   - one thread per cell; differences are scaled by the per-axis 1/d, including in CPML terms;
//   - conductivity: scaleBox multiplies E in caBox by ca before the E update,
//     giving E = ca*E + cb*(curl - J);
//   - sources: E -= cb*prof*ampJ[n0], H -= dt*prof*ampM[n0]; the host supplies one amplitude per
//     step, ampJ[n0] = s((n0+1/2)*dt), ampM[n0] = s(n0*dt) for waveform s, n0 counted from 0;
//     masked (always zero) entries are skipped;
//   - monitors: re += v*cos(omega*t)*dt, im += v*sin(omega*t)*dt in double, with t = (n0+1)*dt for E
//     and (n0+1/2)*dt for H; any number of monitors and frequencies (ACCW per launch);
//   - energy U = sum |E|^2*dt/cb + |H|^2: per-block partial sums in double, added on the host in a
//     fixed order;
//   - the E update does not write the out-of-domain Ex(i = Nx-1), Ey(j = Ny-1), Ez(k = Nz-1).
//
// Interface (state in static variables, one instance per process, mexLock while initialised):
//   fd3_core_mex('init', cfg)            cfg as built by fd3_core.m
//   fd3_core_mex('run', nsteps)
//   U = fd3_core_mex('energy')
//   [re, im] = fd3_core_mex('acc', m)    monitor m (1-based), double gpuArray, np x Nw_m
//   n = fd3_core_mex('n');  F = fd3_core_mex('get', c);  fd3_core_mex('free');
//   m = fd3_core_mex('mem')              1x2 [free total] device memory in bytes
//   fd3_core_mex('sync')                 cudaDeviceSynchronize
#include "mex.h"
#include "gpu/mxGPUArray.h"
#include <cuda_runtime.h>
#include <math.h>
#include <string.h>
#include <vector>
#include <string>

#define ACCW 32      // frequencies per accum launch (2*ACCW double kernel arguments)

static void ck(cudaError_t e, const char *where) {
    if (e != cudaSuccess) mexErrMsgIdAndTxt("fd3core:cuda", "%s: %s", where, cudaGetErrorString(e));
}

struct Term { int t, s, a, sg, isH; int lo[3], hi[3]; int npLo, npHi; float *psi; int pdim[3]; };
struct Src  { int comp, isH; int box[6]; float *prof; std::vector<double> amp; };
struct Mon  { int comp; int box[6]; long long ncell; int nw; std::vector<double> omega; double *re, *im; };

static bool g_init = false;
static int Nx, Ny, Nz; static double g_dt; static float g_id[3]; static long long g_n = 0, Ncell;
static float *F[6];                  // Ex Ey Ez Hx Hy Hz
static float *CB[3];
static int g_caBox[6]; static bool g_hasCa = false; static float *CA[3];
static float *PB[3][2], *PC[3][2], *PK[3][2];   // [axis][E=0,H=1]; PK = 1/kappa - 1
static std::vector<Term> g_terms;
static std::vector<Src> g_src;
static std::vector<Mon> g_mon;
static double *g_part = nullptr; static int g_npart = 0;

// ---------------------------------------------------------------- kernels
__global__ void hUpdateCell(float *__restrict__ Hx, float *__restrict__ Hy, float *__restrict__ Hz,
                            const float *__restrict__ Ex, const float *__restrict__ Ey, const float *__restrict__ Ez,
                            int nx, int ny, int nz, float dt, float idx, float idy, float idz) {
    int i = blockIdx.x * blockDim.x + threadIdx.x, j = blockIdx.y * blockDim.y + threadIdx.y, k = blockIdx.z;
    if (i >= nx || j >= ny) return;
    const size_t sx = 1, sy = nx, sz = (size_t)nx * ny;
    size_t id = i + sy * j + sz * k;
    float ex = __ldg(Ex + id), ey = __ldg(Ey + id), ez = __ldg(Ez + id);
    if (j < ny - 1 && k < nz - 1) Hx[id] -= dt * ((__ldg(Ez + id + sy) - ez) * idy - (__ldg(Ey + id + sz) - ey) * idz);
    if (i < nx - 1 && k < nz - 1) Hy[id] -= dt * ((__ldg(Ex + id + sz) - ex) * idz - (__ldg(Ez + id + sx) - ez) * idx);
    if (i < nx - 1 && j < ny - 1) Hz[id] -= dt * ((__ldg(Ey + id + sx) - ey) * idx - (__ldg(Ex + id + sy) - ex) * idy);
}
__global__ void eUpdateCell(float *__restrict__ Ex, float *__restrict__ Ey, float *__restrict__ Ez,
                            const float *__restrict__ Hx, const float *__restrict__ Hy, const float *__restrict__ Hz,
                            const float *__restrict__ cbx, const float *__restrict__ cby, const float *__restrict__ cbz,
                            int nx, int ny, int nz, float idx, float idy, float idz) {
    int i = blockIdx.x * blockDim.x + threadIdx.x, j = blockIdx.y * blockDim.y + threadIdx.y, k = blockIdx.z;
    if (i >= nx || j >= ny) return;
    const size_t sx = 1, sy = nx, sz = (size_t)nx * ny;
    size_t id = i + sy * j + sz * k;
    bool iin = (i >= 1 && i <= nx - 2), jin = (j >= 1 && j <= ny - 2), kin = (k >= 1 && k <= nz - 2);
    float hx = __ldg(Hx + id), hy = __ldg(Hy + id), hz = __ldg(Hz + id);
    if (jin && kin && i <= nx - 2)
        Ex[id] += __ldg(cbx + id) * ((hz - __ldg(Hz + id - sy)) * idy - (hy - __ldg(Hy + id - sz)) * idz);
    if (iin && kin && j <= ny - 2)
        Ey[id] += __ldg(cby + id) * ((hx - __ldg(Hx + id - sz)) * idz - (hz - __ldg(Hz + id - sx)) * idx);
    if (iin && jin && k <= nz - 2)
        Ez[id] += __ldg(cbz + id) * ((hy - __ldg(Hy + id - sx)) * idx - (hx - __ldg(Hx + id - sy)) * idy);
}

// One CPML term; adds sg*((1/kappa - 1)*D + psi) on top of the bulk update.
// psi has the grid shape with axis a replaced by npLo+npHi. Index q_a -> grid index:
//   E-type: g = (q < lo) ? q : n - ns + q;  H-type (half cell): g = (q < lo) ? q : n - ns - 1 + q
__global__ void cpmlTerm(float *__restrict__ tgt, const float *__restrict__ src, const float *__restrict__ cb,
                         float dt, float ida, float *__restrict__ psi,
                         const float *__restrict__ pb, const float *__restrict__ pc, const float *__restrict__ pk,
                         int a, int sg, int isH, int npLo, int npHi, int p0, int p1, int p2,
                         int lo0, int lo1, int lo2, int hi0, int hi1, int hi2, int nx, int ny, int nz) {
    int q0 = blockIdx.x * blockDim.x + threadIdx.x;
    int q1 = blockIdx.y * blockDim.y + threadIdx.y;
    int q2 = blockIdx.z;
    if (q0 >= p0 || q1 >= p1) return;
    int ns = npLo + npHi, off = isH ? 1 : 0;
    int g0 = q0, g1 = q1, g2 = q2, ga;
    if (a == 0)      { g0 = (q0 < npLo) ? q0 : nx - ns - off + q0; ga = g0; }
    else if (a == 1) { g1 = (q1 < npLo) ? q1 : ny - ns - off + q1; ga = g1; }
    else             { g2 = (q2 < npLo) ? q2 : nz - ns - off + q2; ga = g2; }
    if (g0 < lo0 || g0 > hi0 || g1 < lo1 || g1 > hi1 || g2 < lo2 || g2 > hi2) return;
    size_t sy = (size_t)nx, sz = (size_t)nx * ny;
    size_t st = (a == 0) ? 1 : ((a == 1) ? sy : sz);
    size_t id = g0 + sy * g1 + sz * g2;
    size_t l = q0 + (size_t)p0 * q1 + (size_t)p0 * p1 * q2;
    float dlt = (isH ? (src[id + st] - src[id]) : (src[id] - src[id - st])) * ida;
    float p = pb[ga] * psi[l] + pc[ga] * dlt;
    psi[l] = p;
    float corr = (float)sg * (pk[ga] * dlt + p);
    if (isH) tgt[id] -= dt * corr;
    else     tgt[id] += cb[id] * corr;
}

// Entries held at zero (PEC or outside the domain); c = 0..2 Ex..Ez, 3..5 Hx..Hz, 0-based indices
__device__ bool masked(int c, int i, int j, int k, int nx, int ny, int nz) {
    switch (c) {
        case 0: return j == 0 || j == ny - 1 || k == 0 || k == nz - 1 || i == nx - 1;
        case 1: return i == 0 || i == nx - 1 || k == 0 || k == nz - 1 || j == ny - 1;
        case 2: return i == 0 || i == nx - 1 || j == 0 || j == ny - 1 || k == nz - 1;
        case 3: return j == ny - 1 || k == nz - 1;
        case 4: return i == nx - 1 || k == nz - 1;
        default: return i == nx - 1 || j == ny - 1;
    }
}
__global__ void srcBox(float *__restrict__ f, const float *__restrict__ prof, const float *__restrict__ cb, float a,
                       int c, int i0, int i1, int j0, int j1, int k0, int k1, int nx, int ny, int nz) {
    int ni = i1 - i0 + 1, nj = j1 - j0 + 1, nk = k1 - k0 + 1;
    long long l = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (l >= (long long)ni * nj * nk) return;
    int ii = (int)(l % ni), jj = (int)((l / ni) % nj), kk = (int)(l / ((long long)ni * nj));
    int i = i0 + ii, j = j0 + jj, k = k0 + kk;
    if (masked(c, i, j, k, nx, ny, nz)) return;
    size_t id = (size_t)i + (size_t)nx * j + (size_t)nx * ny * k;
    f[id] -= a * prof[l] * (cb ? cb[id] : 1.f);
}
__global__ void scaleBox(float *__restrict__ E, const float *__restrict__ ca,
                         int i0, int i1, int j0, int j1, int k0, int k1, int nx, int ny) {
    int ni = i1 - i0 + 1, nj = j1 - j0 + 1, nk = k1 - k0 + 1;
    long long l = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (l >= (long long)ni * nj * nk) return;
    int ii = (int)(l % ni), jj = (int)((l / ni) % nj), kk = (int)(l / ((long long)ni * nj));
    size_t id = (size_t)(i0 + ii) + (size_t)nx * (j0 + jj) + (size_t)nx * ny * (k0 + kk);
    E[id] *= ca[l];
}
struct AccArgs { int nw; double c[ACCW], s[ACCW]; };
__global__ void accum(const float *__restrict__ f, double *__restrict__ re, double *__restrict__ im, AccArgs A,
                      int i0, int i1, int j0, int j1, int k0, int nx, int ny) {
    int ni = i1 - i0 + 1, nj = j1 - j0 + 1;
    int ii = blockIdx.x * blockDim.x + threadIdx.x, jj = blockIdx.y * blockDim.y + threadIdx.y, kk = blockIdx.z;
    if (ii >= ni || jj >= nj) return;
    size_t nc = (size_t)ni * nj * gridDim.z;
    size_t l = ii + (size_t)ni * (jj + (size_t)nj * kk);
    size_t id = (size_t)(i0 + ii) + (size_t)nx * (j0 + jj) + (size_t)nx * ny * (k0 + kk);
    double v = (double)f[id];
    for (int w = 0; w < A.nw; ++w) { re[w * nc + l] += v * A.c[w]; im[w * nc + l] += v * A.s[w]; }
}
__global__ void energyK(const float *__restrict__ F0, const float *__restrict__ F1, const float *__restrict__ F2,
                        const float *__restrict__ F3, const float *__restrict__ F4, const float *__restrict__ F5,
                        const float *__restrict__ c0, const float *__restrict__ c1, const float *__restrict__ c2,
                        double dt, long long n, double *__restrict__ part) {
    __shared__ double sh[256];
    double acc = 0;
    for (long long id = (long long)blockIdx.x * blockDim.x + threadIdx.x; id < n; id += (long long)gridDim.x * blockDim.x) {
        double e0 = F0[id], e1 = F1[id], e2 = F2[id], h0 = F3[id], h1 = F4[id], h2 = F5[id];
        acc += e0 * e0 * dt / c0[id] + e1 * e1 * dt / c1[id] + e2 * e2 * dt / c2[id] + h0 * h0 + h1 * h1 + h2 * h2;
    }
    sh[threadIdx.x] = acc; __syncthreads();
    for (int s = blockDim.x / 2; s > 0; s >>= 1) { if (threadIdx.x < s) sh[threadIdx.x] += sh[threadIdx.x + s]; __syncthreads(); }
    if (threadIdx.x == 0) part[blockIdx.x] = sh[0];
}

// ---------------------------------------------------------------- host helpers
static const mxArray *fld(const mxArray *S, const char *name, int idx = 0) {
    const mxArray *f = mxGetField(S, idx, name);
    if (!f) mexErrMsgIdAndTxt("fd3core:init", "cfg is missing field %s", name);
    return f;
}
static double num(const mxArray *S, const char *name, int idx = 0) { return mxGetScalar(fld(S, name, idx)); }
static float *upload(const mxArray *a, size_t nexpect, const char *name) {
    if (mxIsGPUArray(a)) mexErrMsgIdAndTxt("fd3core:init", "%s: the 'mex' backend takes host arrays only", name);
    if (mxGetClassID(a) != mxSINGLE_CLASS || mxGetNumberOfElements(a) != nexpect)
        mexErrMsgIdAndTxt("fd3core:init", "%s: expected single with %zu elements (got %zu)", name, nexpect, (size_t)mxGetNumberOfElements(a));
    float *d = nullptr;
    ck(cudaMalloc(&d, nexpect * sizeof(float)), name);
    cudaError_t e = cudaMemcpy(d, mxGetData(a), nexpect * sizeof(float), cudaMemcpyHostToDevice);
    if (e != cudaSuccess) { cudaFree(d); ck(e, name); }
    return d;
}
// On failure, the allocation is freed before the error is raised
static float *zerosF(size_t n, const char *w) {
    float *d = nullptr; ck(cudaMalloc(&d, n * sizeof(float)), w);
    cudaError_t e = cudaMemset(d, 0, n * sizeof(float)); if (e != cudaSuccess) { cudaFree(d); ck(e, w); }
    return d;
}
static double *zerosD(size_t n, const char *w) {
    double *d = nullptr; ck(cudaMalloc(&d, n * sizeof(double)), w);
    cudaError_t e = cudaMemset(d, 0, n * sizeof(double)); if (e != cudaSuccess) { cudaFree(d); ck(e, w); }
    return d;
}
static void box1(const mxArray *b, int *out, const char *w) {      // 1-based [i0 i1 j0 j1 k0 k1] -> 0-based, range-checked
    if (!mxIsDouble(b) || mxGetNumberOfElements(b) != 6) mexErrMsgIdAndTxt("fd3core:init", "%s: box must be 6 doubles", w);
    for (int q = 0; q < 6; ++q) out[q] = (int)mxGetPr(b)[q] - 1;
    const int Nd[3] = {Nx, Ny, Nz};
    for (int a = 0; a < 3; ++a)
        if (out[2 * a] < 0 || out[2 * a] > out[2 * a + 1] || out[2 * a + 1] >= Nd[a])
            mexErrMsgIdAndTxt("fd3core:init", "%s: box axis %d [%d %d] (1-based) outside 1..%d", w, a + 1, out[2 * a] + 1, out[2 * a + 1] + 1, Nd[a]);
}
template <typename T> static void dfree(T *&p) { if (p) { cudaFree(p); p = nullptr; } }
static void freeAll() {                    // frees the device arrays regardless of g_init
    cudaDeviceSynchronize();
    for (int c = 0; c < 6; ++c) dfree(F[c]);
    for (int c = 0; c < 3; ++c) { dfree(CB[c]); dfree(CA[c]); }
    for (int a = 0; a < 3; ++a) for (int w = 0; w < 2; ++w) { dfree(PB[a][w]); dfree(PC[a][w]); dfree(PK[a][w]); }
    for (auto &t : g_terms) dfree(t.psi);
    for (auto &s : g_src) dfree(s.prof);
    for (auto &m : g_mon) { dfree(m.re); dfree(m.im); }
    g_terms.clear(); g_src.clear(); g_mon.clear();
    dfree(g_part); g_npart = 0;
    g_hasCa = false; g_n = 0;
    if (g_init) { g_init = false; mexUnlock(); }
}
static void atExit() { freeAll(); }

static void doInit(const mxArray *S) {
    freeAll();
    // Periodic boundaries are not supported (checked before any allocation)
    const mxArray *per = mxGetField(S, 0, "per");
    if (per) for (size_t q = 0; q < mxGetNumberOfElements(per); ++q) {
        double v = mxIsLogical(per) ? (double)mxGetLogicals(per)[q] : (mxIsDouble(per) ? mxGetPr(per)[q] : 1.0);
        if (v != 0) mexErrMsgIdAndTxt("fd3core:init", "periodic boundaries not supported: cfg.per(%d) is nonzero (or not double/logical)", (int)q + 1);
    }
    const mxArray *Nm = fld(S, "N");
    if (!mxIsDouble(Nm) || mxGetNumberOfElements(Nm) != 3) mexErrMsgIdAndTxt("fd3core:init", "N must be a 1x3 double");
    const double *N = mxGetPr(Nm);
    Nx = (int)N[0]; Ny = (int)N[1]; Nz = (int)N[2];
    if (Nx < 2 || Ny < 2 || Nz < 2) mexErrMsgIdAndTxt("fd3core:init", "need at least 2 nodes per axis (got %d %d %d)", Nx, Ny, Nz);
    Ncell = (long long)Nx * Ny * Nz;
    g_dt = num(S, "dt");
    const double *d = mxGetPr(fld(S, "d"));
    for (int a = 0; a < 3; ++a) g_id[a] = (float)(1.0 / d[a]);
    for (int c = 0; c < 6; ++c) F[c] = zerosF(Ncell, "field");
    const char *cbn[3] = {"cb1", "cb2", "cb3"};
    for (int c = 0; c < 3; ++c) CB[c] = upload(fld(S, cbn[c]), Ncell, cbn[c]);
    // Conductivity
    const mxArray *cbx = fld(S, "caBox");
    g_hasCa = mxGetNumberOfElements(cbx) == 6 && !mxIsEmpty(fld(S, "ca1"));
    if (g_hasCa) {
        box1(cbx, g_caBox, "caBox");
        size_t nb = (size_t)(g_caBox[1] - g_caBox[0] + 1) * (g_caBox[3] - g_caBox[2] + 1) * (g_caBox[5] - g_caBox[4] + 1);
        const char *can[3] = {"ca1", "ca2", "ca3"};
        for (int c = 0; c < 3; ++c) CA[c] = upload(fld(S, can[c]), nb, can[c]);
    }
    int Nd[3] = {Nx, Ny, Nz};
    const double *npLo = mxGetPr(fld(S, "npLo")), *npHi = mxGetPr(fld(S, "npHi"));
    char nm[16];
    for (int a = 0; a < 3; ++a) for (int w = 0; w < 2; ++w) {
        const char *wn = w ? "H" : "E";
        snprintf(nm, 16, "b%s%d", wn, a + 1);  PB[a][w] = upload(fld(S, nm), Nd[a], nm);
        snprintf(nm, 16, "c%s%d", wn, a + 1);  PC[a][w] = upload(fld(S, nm), Nd[a], nm);
        snprintf(nm, 16, "pk%s%d", wn, a + 1); PK[a][w] = upload(fld(S, nm), Nd[a], nm);
    }
    // 12 CPML terms {target, source, axis, sign}; components 1..6 = Ex Ey Ez Hx Hy Hz
    const int tab[12][4] = {{4,3,2,+1},{4,2,3,-1},{5,1,3,+1},{5,3,1,-1},{6,2,1,+1},{6,1,2,-1},
                            {1,6,2,+1},{1,5,3,-1},{2,4,3,+1},{2,6,1,-1},{3,5,1,+1},{3,4,2,-1}};
    for (int q = 0; q < 12; ++q) {
        Term T; T.t = tab[q][0] - 1; T.s = tab[q][1] - 1; T.a = tab[q][2] - 1; T.sg = tab[q][3];
        T.npLo = (int)npLo[T.a]; T.npHi = (int)npHi[T.a];
        if (T.npLo + T.npHi == 0) continue;
        if (T.npLo < 0 || T.npHi < 0 || T.npLo + T.npHi + 1 > Nd[T.a]) mexErrMsgIdAndTxt("fd3core:init", "invalid CPML cell count on axis %d", T.a + 1);
        T.isH = T.t >= 3; int c = T.t % 3;
        for (int dd = 0; dd < 3; ++dd) {     // range updated by the bulk kernels (matches the reference core masks)
            if (dd == c) { T.lo[dd] = 0; T.hi[dd] = T.isH ? Nd[dd] - 1 : Nd[dd] - 2; }
            else if (T.isH) { T.lo[dd] = 0; T.hi[dd] = Nd[dd] - 2; }
            else { T.lo[dd] = 1; T.hi[dd] = Nd[dd] - 2; }
            T.pdim[dd] = Nd[dd];
        }
        T.pdim[T.a] = T.npLo + T.npHi;
        T.psi = nullptr;
        g_terms.push_back(T);                // registered before psi is allocated
        g_terms.back().psi = zerosF((size_t)T.pdim[0] * T.pdim[1] * T.pdim[2], "psi");
    }
    // Sources
    const mxArray *sa = fld(S, "src");
    int ns = (int)mxGetNumberOfElements(sa);
    for (int q = 0; q < ns; ++q) {
        Src s; s.comp = (int)num(sa, "comp", q) - 1; s.isH = (int)num(sa, "isH", q); s.prof = nullptr;
        if (s.comp < 0 || s.comp > 2 || (s.isH != 0 && s.isH != 1)) mexErrMsgIdAndTxt("fd3core:init", "src(%d): comp must be 1..3 and isH 0/1", q + 1);
        box1(fld(sa, "box", q), s.box, "src.box");
        size_t np = (size_t)(s.box[1] - s.box[0] + 1) * (s.box[3] - s.box[2] + 1) * (s.box[5] - s.box[4] + 1);
        const mxArray *am = fld(sa, "amp", q), *pr = fld(sa, "prof", q);
        if (!mxIsDouble(am) || mxIsComplex(am)) mexErrMsgIdAndTxt("fd3core:init", "src(%d).amp must be real double", q + 1);
        s.amp.assign(mxGetPr(am), mxGetPr(am) + mxGetNumberOfElements(am));
        g_src.push_back(s);
        g_src.back().prof = upload(pr, np, "src.prof");
    }
    // Monitors
    const mxArray *ma = fld(S, "mon");
    int nm2 = (int)mxGetNumberOfElements(ma);
    for (int q = 0; q < nm2; ++q) {
        Mon M; M.comp = (int)num(ma, "comp", q) - 1; M.re = M.im = nullptr;
        if (M.comp < 0 || M.comp > 5) mexErrMsgIdAndTxt("fd3core:init", "mon(%d): comp must be 1..6", q + 1);
        box1(fld(ma, "box", q), M.box, "mon.box");
        M.ncell = (long long)(M.box[1] - M.box[0] + 1) * (M.box[3] - M.box[2] + 1) * (M.box[5] - M.box[4] + 1);
        const mxArray *om = fld(ma, "omega", q);
        if (!mxIsDouble(om) || mxIsComplex(om)) mexErrMsgIdAndTxt("fd3core:init", "mon(%d).omega must be real double", q + 1);
        M.nw = (int)mxGetNumberOfElements(om);
        M.omega.assign(mxGetPr(om), mxGetPr(om) + M.nw);
        g_mon.push_back(M);
        Mon &B = g_mon.back();
        size_t na = (size_t)M.ncell * (M.nw > 0 ? M.nw : 1);
        B.re = zerosD(na, "acc"); B.im = zerosD(na, "acc");
    }
    g_npart = 1024; g_part = zerosD(g_npart, "part");
    ck(cudaDeviceSynchronize(), "init");
    g_init = true; g_n = 0;
    mexLock();
}

static void launchTerms(bool H) {
    float dtf = (float)g_dt;
    for (auto &T : g_terms) {
        if ((T.t >= 3) != H) continue;
        dim3 cb3(32, 8), cg3((T.pdim[0] + 31) / 32, (T.pdim[1] + 7) / 8, T.pdim[2]);
        int w = H ? 1 : 0;
        cpmlTerm<<<cg3, cb3>>>(F[T.t], F[T.s], H ? nullptr : CB[T.t], dtf, g_id[T.a], T.psi,
            PB[T.a][w], PC[T.a][w], PK[T.a][w], T.a, T.sg, T.isH, T.npLo, T.npHi,
            T.pdim[0], T.pdim[1], T.pdim[2], T.lo[0], T.lo[1], T.lo[2], T.hi[0], T.hi[1], T.hi[2], Nx, Ny, Nz);
    }
}
static void launchSrc(bool H, long long n0) {
    for (auto &s : g_src) {
        if ((bool)s.isH != H) continue;
        if (n0 >= (long long)s.amp.size()) mexErrMsgIdAndTxt("fd3core:run", "step %lld exceeds amplitude sequence length %zu", n0, s.amp.size());
        long long np = (long long)(s.box[1] - s.box[0] + 1) * (s.box[3] - s.box[2] + 1) * (s.box[5] - s.box[4] + 1);
        float a = H ? (float)(g_dt * s.amp[n0]) : (float)s.amp[n0];
        int c = s.comp + (H ? 3 : 0);
        srcBox<<<(unsigned)((np + 255) / 256), 256>>>(F[c], s.prof, H ? nullptr : CB[s.comp], a, c,
            s.box[0], s.box[1], s.box[2], s.box[3], s.box[4], s.box[5], Nx, Ny, Nz);
    }
}
static void doRun(long long nsteps) {
    dim3 blk(32, 8), grd3((Nx + 31) / 32, (Ny + 7) / 8, Nz);
    float dtf = (float)g_dt;
    for (long long it = 0; it < nsteps; ++it) {
        long long n0 = g_n;                                  // 0-based
        hUpdateCell<<<grd3, blk>>>(F[3], F[4], F[5], F[0], F[1], F[2], Nx, Ny, Nz, dtf, g_id[0], g_id[1], g_id[2]);
        launchTerms(true);
        launchSrc(true, n0);
        if (g_hasCa) {
            long long nb = (long long)(g_caBox[1] - g_caBox[0] + 1) * (g_caBox[3] - g_caBox[2] + 1) * (g_caBox[5] - g_caBox[4] + 1);
            for (int c = 0; c < 3; ++c)
                scaleBox<<<(unsigned)((nb + 255) / 256), 256>>>(F[c], CA[c], g_caBox[0], g_caBox[1], g_caBox[2], g_caBox[3], g_caBox[4], g_caBox[5], Nx, Ny);
        }
        eUpdateCell<<<grd3, blk>>>(F[0], F[1], F[2], F[3], F[4], F[5], CB[0], CB[1], CB[2], Nx, Ny, Nz, g_id[0], g_id[1], g_id[2]);
        launchTerms(false);
        launchSrc(false, n0);
        for (auto &M : g_mon) {
            double t = (M.comp < 3) ? (n0 + 1) * g_dt : (n0 + 0.5) * g_dt;
            dim3 ab(32, 8), ag((M.box[1] - M.box[0] + 32) / 32, (M.box[3] - M.box[2] + 8) / 8, M.box[5] - M.box[4] + 1);
            for (int w0 = 0; w0 < M.nw; w0 += ACCW) {          // batches of ACCW; column w starts at w*ncell
                AccArgs A; A.nw = (M.nw - w0 < ACCW) ? (M.nw - w0) : ACCW;
                for (int w = 0; w < A.nw; ++w) { A.c[w] = cos(M.omega[w0 + w] * t) * g_dt; A.s[w] = sin(M.omega[w0 + w] * t) * g_dt; }
                size_t off = (size_t)w0 * M.ncell;
                accum<<<ag, ab>>>(F[M.comp], M.re + off, M.im + off, A, M.box[0], M.box[1], M.box[2], M.box[3], M.box[4], Nx, Ny);
            }
        }
        g_n = n0 + 1;
    }
    ck(cudaGetLastError(), "run");
}
static double doEnergy() {
    energyK<<<g_npart, 256>>>(F[0], F[1], F[2], F[3], F[4], F[5], CB[0], CB[1], CB[2], g_dt, Ncell, g_part);
    std::vector<double> h(g_npart);
    ck(cudaMemcpy(h.data(), g_part, g_npart * sizeof(double), cudaMemcpyDeviceToHost), "energy");
    double U = 0; for (int q = 0; q < g_npart; ++q) U += h[q];
    return U;
}

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    mxInitGPU();
    mexAtExit(atExit);
    if (nrhs < 1 || !mxIsChar(prhs[0])) mexErrMsgIdAndTxt("fd3core:arg", "first argument must be a command string");
    char cmd[16]; mxGetString(prhs[0], cmd, 16);
    if (!strcmp(cmd, "init")) {
        if (nrhs < 2 || !mxIsStruct(prhs[1])) mexErrMsgIdAndTxt("fd3core:arg", "init requires a cfg struct");
        doInit(prhs[1]); return;
    }
    if (!strcmp(cmd, "free")) { freeAll(); return; }
    if (!strcmp(cmd, "mem")) {
        size_t fr, to; ck(cudaMemGetInfo(&fr, &to), "mem");
        plhs[0] = mxCreateDoubleMatrix(1, 2, mxREAL); mxGetPr(plhs[0])[0] = (double)fr; mxGetPr(plhs[0])[1] = (double)to;
        return;
    }
    if (!g_init) mexErrMsgIdAndTxt("fd3core:state", "not initialised");
    if (!strcmp(cmd, "n")) { plhs[0] = mxCreateDoubleScalar((double)g_n); return; }
    if (!strcmp(cmd, "sync")) { ck(cudaDeviceSynchronize(), "sync"); return; }
    if (!strcmp(cmd, "run")) {
        if (nrhs < 2) mexErrMsgIdAndTxt("fd3core:arg", "run requires a step count");
        double ns = mxGetScalar(prhs[1]);
        if (ns < 0 || ns != (double)(long long)ns) mexErrMsgIdAndTxt("fd3core:arg", "step count must be a nonnegative integer");
        doRun((long long)ns); return;
    }
    if (!strcmp(cmd, "energy")) { plhs[0] = mxCreateDoubleScalar(doEnergy()); return; }
    if (!strcmp(cmd, "get")) {
        if (nrhs < 2) mexErrMsgIdAndTxt("fd3core:arg", "get requires a component 1..6");
        int c = (int)mxGetScalar(prhs[1]) - 1;
        if (c < 0 || c > 5) mexErrMsgIdAndTxt("fd3core:arg", "component must be 1..6 (got %d)", c + 1);
        mwSize dims[3] = {(mwSize)Nx, (mwSize)Ny, (mwSize)Nz};
        mxGPUArray *g = mxGPUCreateGPUArray(3, dims, mxSINGLE_CLASS, mxREAL, MX_GPU_DO_NOT_INITIALIZE);
        ck(cudaMemcpy(mxGPUGetData(g), F[c], Ncell * sizeof(float), cudaMemcpyDeviceToDevice), "get");
        plhs[0] = mxGPUCreateMxArrayOnGPU(g); mxGPUDestroyGPUArray(g);
        return;
    }
    if (!strcmp(cmd, "acc")) {
        int m = (int)mxGetScalar(prhs[1]) - 1;
        if (m < 0 || m >= (int)g_mon.size()) mexErrMsgIdAndTxt("fd3core:arg", "no monitor %d", m + 1);
        Mon &M = g_mon[m];
        mwSize dims[2] = {(mwSize)M.ncell, (mwSize)M.nw};
        for (int ri = 0; ri < 2; ++ri) {
            mxGPUArray *g = mxGPUCreateGPUArray(2, dims, mxDOUBLE_CLASS, mxREAL, MX_GPU_DO_NOT_INITIALIZE);
            ck(cudaMemcpy(mxGPUGetData(g), ri ? M.im : M.re, M.ncell * M.nw * sizeof(double), cudaMemcpyDeviceToDevice), "acc");
            plhs[ri] = mxGPUCreateMxArrayOnGPU(g); mxGPUDestroyGPUArray(g);
        }
        return;
    }
    mexErrMsgIdAndTxt("fd3core:arg", "unknown command %s", cmd);
}
