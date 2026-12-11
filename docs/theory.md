# Theory notes

Derivations behind the implementation. Units: lengths in um, c = 1, eps0 = mu0 = 1; frequency-domain quantities use the time convention exp(-i omega t).

- [3D FDTD engine](#3d-fdtd-engine)
- [2D FDFD engine](#2d-fdfd-engine)
- [Grating-coupler measurements](#grating-coupler-measurements)
- [2D time-domain reference engine (tests)](#2d-time-domain-reference-engine-tests)
- [Design parameterization (grating-coupler example)](#design-parameterization-grating-coupler-example)

## 3D FDTD engine

### 3D Yee FDTD update (fd3_coreRef, fd3_core_mex)

Units: length in um, c = 1, eps0 = mu0 = 1, mu = 1. Time convention for frequency-domain
quantities: exp(-i omega t).

#### Grid

| component | position of index (i,j,k) |
|---|---|
| Ex | (i+1/2, j, k) |
| Ey | (i, j+1/2, k) |
| Ez | (i, j, k+1/2) |
| Hx | (i, j+1/2, k+1/2) |
| Hy | (i+1/2, j, k+1/2) |
| Hz | (i+1/2, j+1/2, k) |

On a non-periodic axis, node planes 1 and N are PEC (tangential E = 0) and components that would
lie outside the domain (half cell N) are held at zero. On a periodic axis node N+1 is node 1.

#### Update equations

    H^{n+1/2} = H^{n-1/2} - dt (curl_e E^n + M^n)
    E^{n+1}   = ca E^n + cb (curl_h H^{n+1/2} - J^{n+1/2})
    ca = (1 - s)/(1 + s),  cb = (dt/eps)/(1 + s),  s = sigma dt / (2 eps)

This is the semi-implicit discretisation

    eps (E^{n+1} - E^n)/dt + sigma (E^{n+1} + E^n)/2 = curl_h H - J.

curl_e uses forward differences divided by d(a), curl_h backward differences divided by d(a);
the cell size d(a) may differ per axis.

In the reference core ca is applied only inside a box (caBox): the bulk update computes
E0 + cb curl, and (ca - 1) E0 is added inside the box. The CUDA core instead multiplies E in the box
by ca before the bulk update.

#### CPML (Roden & Gedney 2000)

Inside the absorbing layers each difference D is replaced by

    D -> D / kappa + psi,    psi <- b psi + c D.

Forward differences (H update) live on half cells and use the H profile (bH, cH, kH); backward
differences (E update) live on nodes and use the E profile (bE, cE, kE). With npLo / npHi
absorbing cells on the low / high side of an axis with n nodes, the term ranges are

- E-type (nodes): 1..npLo and n-npHi+1..n,
- H-type (half cells): 1..npLo and n-npHi..n-1.

The CUDA core stores PK = 1/kappa - 1 and adds sg ((1/kappa - 1) D + psi) on top of the bulk update.

#### Sources

Source q: type 'J' (electric) or 'M' (magnetic), component, box, spatial profile prof, and an amplitude
sequence amp. At step n (counted from 0) amp(n+1) is used:

- J: cb prof amp is subtracted in the E update (time (n+1/2) dt);
- M: dt prof amp is subtracted in the H update (time n dt).

#### Running DFT

    F(omega) = sum_n f(t_n) exp(+i omega t_n) dt

with t_n = (n+1) dt for E (E^{n+1}) and (n+1/2) dt for H. Samples are converted to double before
the multiplication.

#### Field energy

    U = sum |E|^2 dt/cb + |H|^2

The decay residual of fd3_simulate is sqrt(U/Umax).

### Cell-to-edge material averaging and its transpose (fd3_cellToEdge)

Material (eps, sigma) is defined per cell. Each E component lives on a Yee edge, shared by four
cells:

| component | position | cells |
|---|---|---|
| Ex(i,j,k) | (i+1/2, j, k) | (i, j-1 or j, k-1 or k) |
| Ey(i,j,k) | (i, j+1/2, k) | (i-1 or i, j, k-1 or k) |
| Ez(i,j,k) | (i, j, k+1/2) | (i-1 or i, j-1 or j, k) |

Rules:

- `edge4avg` (default): E = A C, the arithmetic mean of the four cells.
- `edge4harm`: E = 1 / (A (1/C)), the harmonic mean.

On non-periodic axes the outermost node layer copies the nearest cell; periodic axes wrap. The
node count is N = size(C) + ~per.

#### Implementation

A is a tensor product of 1D sparse matrices applied along each axis:

- average matrix: node j = (cell j-1 + cell j)/2 (ends: nearest cell);
- own matrix: half cell i+1/2 = cell i (non-periodic: the extra entry copies the last cell).

For Ex the own matrix acts along x and averages along y and z, and analogously for Ey, Ez.

#### Transpose (adjoint)

Given gradients G{c} with respect to the edge values, the gradient with respect to the cells is

- `edge4avg`: g = sum_c A_c^T G{c};
- `edge4harm`: with E_c = 1/(A_c (1/C)), dE_c/dC = E_c^2 A_c diag(1/C^2), so
  g = (sum_c A_c^T (E_c^2 .* G{c})) ./ C^2. This requires the forward cell array C.

The 1D transposes are the transposes of the same sparse matrices.

### Discrete waveguide mode (fd3_mode)

The mode solver uses the same discrete Yee operator as the FDTD simulator, including the
time-discretisation correction.

Fields vary as exp(i beta x - i omega t), propagation along +x.

- The Yee x difference acting on exp(i beta x) gives i K with K = (2/dx) sin(beta dx/2).
- Leapfrog time stepping replaces omega by Omega = (2/dt) sin(omega dt/2).

Dy+, Dz+ are forward differences (node -> half cell) and Dy-, Dz- backward differences
(Dy- = -Dy+^T). Eliminating the longitudinal components

    Ex = (i/(Omega epsx)) (Dy- Hz - Dz- Hy)
    Hx = (-i/Omega) (Dy+ Ez - Dz+ Ey)

gives, for e = [Ey; Ez] and h = [Hy; Hz],

    K Ey =  Omega Hz + (1/Omega) Dy+ epsx^-1 (Dy- Hz - Dz- Hy)
    K Ez = -Omega Hy + (1/Omega) Dz+ epsx^-1 (Dy- Hz - Dz- Hy)
    K Hy = -Omega epsz Ez - (1/Omega) Dy- (Dy+ Ez - Dz+ Ey)
    K Hz =  Omega epsy Ey - (1/Omega) Dz- (Dy+ Ez - Dz+ Ey)

In block form K e = P h and K h = Q e, so

    P Q e = K^2 e.

The eigenproblem is solved near (Omega n_max)^2; then h = Q e / K and

    beta = (2/dx) asin(K dx/2),   neff = beta / omega.

Boundary conditions: the window edges are PEC (tangential E = 0, Dirichlet ends of the node
unknowns). In a half-domain run y = 0 is the same PEC symmetry plane.
For a y-periodic thin slice (one node in y) the y differences are zero.

H is stored with its phase referenced to its own half-cell x position. For overlap on a node plane,
the two half-cell H samples are averaged, which for a mode gives Hm cos(beta dx/2); fd3_mode
returns the monitor-ready mode with this factor (and the sign of H flipped for -x propagation).

Mode selection: by default the mode with the largest K^2. For a wide (multimode) output waveguide,
the 8 largest-K^2 modes are computed and the first with no sign change in the y profile of Ey
(summed over z) and with Ey holding more than half of |e|^2 is taken as TE0.

### Plane monitors, flux and modal overlap (fd3_planeMon)

#### Placement

A monitor plane is the node plane p normal to axis a, with tangential axes (b, c) in right-handed
order: (a,b,c) = (x,y,z), (y,z,x), (z,x,y). On that plane

- Eb lies on half cells along b and nodes along c, Ec on nodes along b and half cells along c;
- Hc and Hb lie on the half-cell planes p-1/2 and p+1/2 (array indices p-1 and p).

Averaging the two H planes gives H_bar on the node plane, so (Eb, Hc_bar) and (Ec, Hb_bar) are
co-located pairs. The two pairs live on different point sets.

Quadrature weights: trapezoidal along node directions (end weights 1/2), 1 along half-cell
directions (and along periodic directions); cell area dA = d(b) d(c).

#### Flux

    P = s (1/2) Re sum (E x conj(H_bar)) . a  w dA,
    (E x H*) . a = Eb conj(Hc) - Ec conj(Hb),

toward s*a (s = +/-1).

#### Modal overlap

For a mode (Em, Hm) on the same points (H_bar of a mode equals Hm cos(beta dx/2)), the overlap
toward s*a uses tangential order (1,2) = (b, c) for s > 0 and (c, b) for s < 0:

    a = (1/4) sum [E1 conj(Hm2) - E2 conj(Hm1) + conj(Em1) H2 - conj(Em2) H1] w dA.

The two point sets are stacked into one vector, each field padded with zeros on the other pair's
points. The quadrature weights multiply the simulated fields.

#### Overlap as a linear functional

The overlap amplitude is linear in the simulated fields:

    a = sum cE . E + sum cH . H,

with, for s > 0,

    cEb =  (dA/4) wb conj(Hm_c),   cEc = -(dA/4) wc conj(Hm_b),
    cHc =  (dA/4) wb conj(Em_b),   cHb = -(dA/4) wc conj(Em_c),

and the roles of b and c swapped (with signs as in the formula) for s < 0. Because the H samples
used in the overlap are averages of two half-cell planes, the H coefficients are the transpose of
that average: each half-cell plane receives 1/2 of the coefficient. These coefficients are used to
build adjoint and port sources.

### Adjoint gradient assembly for 3D FDTD (fd3_grad)

#### Objective

`CE = |a|^2 / (Pm * Pin)`, where `a` is the overlap of the field on the monitor plane with the
target mode (TE0 travelling toward -x, at lam0). The adjoint source is the coefficient vector of
the overlap functional divided by the cell volume `V` (`fd3_src 'coef'`).

#### Discrete prefactors

Derived from the discrete update equations:

    da/d(eps_e)   = ( i * Omega * V / s ) * Ea_e * Ef_e
    da/d(sigma_e) = ( -C * V / s )        * Ea_e * Ef_e
    dCE/dp        = 2 Re[ conj(a) * da/dp ] / (Pm * Pin)

with

- `Omega = (2/dt) sin(w dt/2)` (discrete-time angular frequency),
- `C = cos(w dt/2)`,
- `V = dx * dy * dz`,
- `s` the discrete spectrum of the adjoint source time function (J sampling at `(n+1/2) dt`).

`Ea_e` and `Ef_e` are the adjoint and forward frequency-domain E fields on Yee edge `e`. fd3_grad
asserts that the relative difference of the source spectra of the J sampling and the M sampling
is below 1e-8.

#### From edges to pixels

The edge gradients are mapped back to cells with the transpose (adjoint) of the cell-to-edge
material map that was used to build the material (`edge4avg`, or `edge4harm` with the cell
permittivities `epsCb`). The transpose is evaluated on the design box grown by one cell.
The cell gradients are then summed over z through the design layer to give one value per pixel.

## 2D FDFD engine

### 2D TE FDFD operator with symmetrised SC-PML (fd2_operator)

Time convention: physical field = Re[E(x,z) exp(-i omega t)]. Units um, c = eps0 = mu0 = 1, so
omega = 2 pi / lambda in 1/um. Loss corresponds to eps = eps' + i eps'' with eps'' > 0.

Continuous equation (mu = 1, Ey only):

    -d/dx(dEy/dx) - d/dz(dEy/dz) - omega^2 eps_c Ey = i omega Jy,
    eps_c = eps_r + i sigma/omega.

Stretched-coordinate PML: d/dx -> (1/sx) d/dx, d/dz -> (1/sz) d/dz. Multiplying the equation by
sx sz gives the symmetric form (Shin & Fan, J. Comput. Phys. 231, 3406 (2012)):

    A = Dx^T diag(sz/sx_h) Dx + Dz^T diag(sx/sz_h) Dz - omega^2 diag(sx sz eps_c),
    A Ey = i omega W .* Jy,   W = sx sz (at the Ey points).

Dx is the forward difference from Ey (integer points) to (i+1/2, k), the Hz points; Dz maps Ey to
(i, k+1/2), the Hx points. Both contain only +/-1/d, so Dx^T D Dx is symmetric and A = A^T
(complex symmetric, not Hermitian).

Boundaries: Dirichlet (Ey = 0 outside the grid, difference matrix (n+1) x n) or periodic along x
(n x n, wrapped).

Magnetic field from Ey when needed:

    Hx = (i/omega) dEy/dz,   Hz = -(i/omega) dEy/dx.

### Discrete Poynting flux in 2D TE (fd2_flux)

With time convention `exp(-i*omega*t)`:

    Hx = (i/omega) dEy/dz,   Hz = -(i/omega) dEy/dx
    Sx = (1/2) Re(Ey conj(Hz)) = (1/(2 omega)) Im(conj(Ey) dEy/dx)

and analogously for Sz. The discrete plane is placed on a half cell, between columns c and c+1
(`dir = 'x'`) or rows c and c+1 (`dir = 'z'`):

    Sx(c+1/2) = (1/(2 omega)) Im( conj(E_c) (E_{c+1} - E_c) / dx )

For any box outside the PML that contains no sources,

    (outgoing flux) + (omega/2) sum eps'' |E|^2 dA = 0

holds exactly for the discrete FDFD operator. The flux is per unit length in y.

#### Identity with sources

For a box outside the PML containing a current J, the discrete identity reads

    (outgoing flux) + (omega/2) sum eps'' |E|^2 dA = -(1/2) Re sum conj(E) J dA

Derivation:
along one row in x, with the forward difference g_{i+1/2} = (E_{i+1} - E_i)/dx, summation by
parts shows that the imaginary part of sum_{i=a}^{b} conj(E_i) (Dx.' Dx E)_i dx reduces to the two
end terms Im(conj(E_b) g_{b+1/2}) and Im(conj(E_a) g_{a-1/2}), which are the discrete fluxes through
the left and right faces of the box; the z direction is identical. Multiplying A E = i omega J by
conj(E), summing over the box and taking the imaginary part gives the identity.
tests/t10_fdVacuumFlux checks it in an all-air box (eps'' = 0).

### Discrete slab mode of the 2D FDFD operator (fd2_slabMode)

In a grid column without x-PML, the ansatz

    E(i,k) = phi_k * exp(i * beta * x_i)

is inserted into the 2D FDFD operator. The x part becomes `sz_k * kappa * phi_k` with

    kappa = (2 - 2 cos(beta dx)) / dx^2

so `phi` satisfies the generalized eigenproblem

    [ Dz.' diag(1/sz_h) Dz - omega^2 diag(sz eps) ] phi = -kappa diag(sz) phi

where `sz` and `sz_h` are the z-PML stretch factors on integer and half points. `beta` follows
from `kappa` as `beta = (2/dx) asin(sqrt(kappa) dx / 2)`.

The pair (phi, beta) is an exact solution of the 2D discrete equations in a straight waveguide.
The waveguide-port source (`fd2_portSource`) and the target mode of the overlap use it.

The eigenvalue is chosen nearest to `kappa` evaluated at an effective-index guess; `fd2_context`
passes the neff of `slabTE0Analytic`.

### Modal overlap as a linear functional in 2D TE (fd2_monitor)

#### Overlap

With the modal overlap of `modeOverlap`,

    a   = (1/4) sum[ Ea conj(Hmb) + conj(Ema) Hb ] dA
    Pm  = (1/2) Re sum[ Ema conj(Hmb) ] dA
    eta = |a|^2 / Pm

For 2D TE only `Ea = Ey` and one tangential H component `Hb` are present. The tangential
components `a = y`, `b` satisfy `a x b = n`:

- `dir = 'x'` (vertical plane on column c), `n = dirSign * x`: `b = dirSign * z`, `Hb = dirSign * Hz`
- `dir = 'z'` (horizontal plane on row c), `n = dirSign * z`: `b = -dirSign * x`, `Hb = -dirSign * Hx`

#### H on the Ey plane

H lives on half cells. On the plane of `Ey` it is taken as the mean of the two adjacent
half-cell values:

    Hz(c) = -(i/omega) (E_{c+1} - E_{c-1}) / (2 dx)
    Hx(c) =  (i/omega) (E_{c+1} - E_{c-1}) / (2 dz)

For a one-directional discrete mode `eta` equals the power carried by that mode; the same mode
travelling in the opposite direction gives zero overlap.

#### Linear functional and adjoint source

Since `Hb = g (E_{c+1} - E_{c-1})` is linear in E, the overlap is `a = cvec.' * E(:)` with

    cvec(c)   = (1/4) conj(Hmb) dA
    cvec(c+1) = (1/4) conj(Em) g dA
    cvec(c-1) = -(1/4) conj(Em) g dA

`cvec` is also the right-hand side of the adjoint system.

### Adjoint gradient for the 2D FDFD direct solve (fdfdGradTE)

The gradient follows from the discrete system.

#### System and objective

- Discrete system: `A E = b`, with `A` complex symmetric (`A = A.'`). On design cells (outside
  the PML, `W = 1`) the diagonal entry is `-omega^2 * eps_c`, with
  `eps_c = eps' + i*sigma/omega` (time convention `exp(-i*omega*t)`).
- Objective: `CE = |a|^2 / (Pm * Pin)`, where `a = c.' * E` is the modal overlap written as a
  linear combination of `E` (`c` is `cvec` from `fd2_monitor`). `b`, `Pm` and `Pin` do not depend
  on the design (`Pin` comes from a separate vacuum reference run).

#### Derivation

    dE/dp = -A^{-1} (dA/dp) E
    da/dp = -c.' A^{-1} (dA/dp) E = -Lam.' (dA/dp) E,   Lam = A^{-T} c = A^{-1} c

Because `A` is symmetric, the adjoint system uses the same factorization as the forward solve
(`fd2_solve`). Only the diagonal entry of cell `j` depends on its parameters:

    dA/d(eps'_j)  = -omega^2
    dA/d(sigma_j) = -omega^2 * (i/omega) = -i*omega

hence

    da/d(eps'_j)  = omega^2 * Lam_j * E_j
    da/d(sigma_j) = i*omega * Lam_j * E_j
    dCE/dp        = 2 Re[ conj(a) * da/dp ] / (Pm * Pin)

The adjoint field `Lam` is the solution with source `c` placed on the monitor plane. `sigma` is in
units with `eps0 = 1`, `c = 1`.

## Grating-coupler measurements

### Power budget of the fiber-excited solution (fd2_budget, fd3_budget)

#### Box and fields

The flux box is split by the source plane into two halves:

- lower half (below the source row/plane): total field `E`; the half contains no source;
- upper half (source plane up to the reflection plane, all air): scattered field `Es = E - E0`,
  where `E0` is the vacuum reference run. `Es` satisfies the source-free equations there.

#### Budget terms (all divided by the incident power Pin)

    wg    modal overlap with the -x TE0 mode at the monitor plane
    up    +z flux of Es through the reflection plane
    down  -z flux of E through the substrate plane
    side  outward flux through the side faces (E below, Es above) minus wg
    abs   power absorbed in the lower half
    closure = 1 - (wg + up + down + side + abs)


Absorption:

- 2D (FDFD): `abs = (omega/2) sum Im(eps_c) |E|^2 dA`;
- 3D (FDTD, running DFT): `abs = (C/2) sum sigma_e |E_e|^2 V` with `C = cos(omega dt/2)`.

#### Discrete identities

`Pcut` is the net -z flux of `E` through the plane just below the source, and `Pup(Es)` the
+z flux of `Es` through the same plane. Discrete Poynting balance in each half gives

    lower:  Pcut    = down + sides(lower) + abs
    upper:  Pup(Es) = up + sides(upper)

These hold exactly for the discrete operator (to solver precision in 2D, to the level of the
decay residual in 3D).

#### Closure

On the plane just below the source, the total field is the sum of an incident and a reflected part,
so that

    Pcut = Pin - Pup(Es) + X

where `X` is the cross term between the incident and reflected waves. Summing the budget terms
and using both identities,

    wg + up + down + side + abs = (Pcut + Pup(Es)) / Pin
    closure = 1 - (Pcut + Pup(Es)) / Pin = -X / Pin

fd2_budget returns X / Pin as `B.X`.

## 2D time-domain reference engine (tests)

### Adjoint gradient for the 2D TE FDTD reference engine (adjointGradTE)

The coefficients follow from the discrete update equations of `fdtd2dTE`.

#### Objective

    F = |a|^2 / Pm,    a = sum_j cE_j * Ey_j + sum_j cH_j * Hz_j

`a` is the modal overlap on the monitor plane, written as a linear combination of the
frequency-domain fields.

#### Two runs

- Forward: the original source; gives the frequency-domain field `Ef` on the design cells.
- Adjoint: electric current `Jy = -cE * s(t)` and magnetic current `Mz = cH * s(t)` on the monitor
  plane; gives `Ea` on the design cells.


#### Derivation

In the frequency domain the discrete equations read `A * Ey = rhs`, with `A` complex symmetric
(the two halves of the discrete curl are transposes of each other). With the DFT kernel
`exp(+i*omega*t)`, the time difference and time average in the Ey update,
`(eps/dt)(Ey^{n+1} - Ey^n) + (sig/2)(Ey^{n+1} + Ey^n)`, become `-i*Omega*eps + C*sigma`, so a change
of `eps` or `sigma` modifies only the diagonal of `A` by

    -i*Omega*d(eps_i) + C*d(sigma_i),    Omega = (2/dt) sin(omega*dt/2),  C = cos(omega*dt/2)

By reciprocity of the symmetric system,

    delta(a) = -(1/sHat) * sum_i Ea_i * Ef_i * (-i*Omega*d(eps_i) + C*d(sigma_i))

where `sHat` is the discrete spectrum of the adjoint source time function (`fdtd2dTE` output
`.sInt`).

#### Result

    da/d(eps_i)   =  (i * Omega / sHat) * Ea_i * Ef_i
    da/d(sigma_i) = -(C / sHat) * Ea_i * Ef_i
    dF/dp         = 2 * Re[ conj(a) / Pm * da/dp ]

The gradient is checked against finite differences in `tests/t05_adjoint2d.m`.

## Design parameterization (grating-coupler example)

Implemented in `examples/grating_coupler/parameterization/`.

The design variable xi lives on pixels of the design region (xi = 0 silicon, xi = 1 air). One pixel is one grid
cell in x-y and is extruded through the device layer. The chain from xi to material, for one robust variant c:

    xi  --conicFilter-->  xi_t  --tanhProjection(beta, eta_c)-->  xi_b  --epsInterp-->  eps
                                                                   \--dampingSigma-->  sigma

#### Conic filter

    xi_t_i = sum_{j in D} h_ij xi_j / sum_{j in D} h_ij,    h_ij = max(0, R - |r_i - r_j|)

Both sums run over the design region only. The filter
is symmetric, so its transpose is the same convolution applied to g ./ (sum of weights).

#### Projection and robust variants

    xi_b = [tanh(beta eta) + tanh(beta (xi_t - eta))] / [tanh(beta eta) + tanh(beta (1 - eta))]

Eroded, nominal and dilated variants use three thresholds eta on the same filtered field. The objective is the
minimum over the variants (worst case). beta is raised in steps during the optimization.

#### Permittivity and artificial damping

    eps   = eps_si + xi_b (eps_air - eps_si)
    sigma = eps0 omega0 alpha_a xi (1 - xi)

sigma is the conductivity equivalent at omega0 of the imaginary permittivity
eps'' = alpha_a xi (1 - xi). The field xi in sigma is the projected field xi_b (default) or the
filtered field xi_t (option dampField).

#### Gradient back to xi

materialToDesignGrad applies, in reverse order, the derivatives of epsInterp and dampingSigma, the projection
derivative and the filter transpose.

#### Binarization and feature size

The final layout of variant c is xi_t > eta_c (binarize). minFeature1d / fd3_minFeature2d / minFeature report the
smallest solid and void features by run lengths, morphological opening (Image Processing Toolbox) and the imageruler
package.
