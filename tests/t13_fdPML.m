function res = t13_fdPML()
%T13_FDPML  Waveguide-port source, PML reflection and PML-thickness convergence (2D FDFD).
%   RES = T13_FDPML() checks that the port source launches a unidirectional discrete mode
%   (eta/Pmode = 1 downstream), the PML reflection for the guided mode and for a normally
%   incident plane wave, and the change of CE / reflections when the PML grows from 1.0 to 1.5 um.
res = {};
S0 = fd2_scene();
P = S0.P;
w = 2 * pi / P.lam0;

% ---- Straight waveguide (220 nm slab across the domain), port launches toward +x into the PML ----
S = S0;
S.eps_bg(:, S.kSi) = P.eps_si;
S.key = [S0.key '_straight'];
C = fd2_context(S, P.lam0);
A = fd2_operator(C.G, complex(S.eps_bg), w);
b = fd2_portSource(S, A, C.M, S.iPort, w);
[E, rs] = fd2_solve(A, b);
sb = sin(C.M.beta * S.dx) / (w * S.dx);
span = S.inZ;
xs = [-5 0 5];
eta = zeros(size(xs));
for q = 1:numel(xs)
    [~, ic] = min(abs(S.xs - xs(q)));
    m = fd2_monitor(S, w, 'x', ic, +1, span, C.M.phi(span), sb * C.M.phi(span));
    eta(q) = fd2_eta(m, E) / C.Pmode;
end
Rpml = fd2_eta(C.monRef, E) / C.Pmode;
leak = -fd2_flux(E, S, w, 'x', S.iRef, span) / C.Pmode;
res(end+1, :) = {'Port source in straight waveguide: eta/Pmode at 3 downstream planes', all(abs(eta - 1) < 1e-6), ...
    sprintf('x = -5/0/+5 um: 1 - eta/Pmode = %.1e / %.1e / %.1e; residual %.1e', 1 - eta, rs)};
res(end+1, :) = {'PML reflection: guided mode into right PML, TE0 power back upstream', Rpml < 1e-6, ...
    sprintf('R = %.2e (%.1f dB); total upstream -x flux/Pmode = %.2e', Rpml, 10 * log10(Rpml), leak)};

% ---- Plane wave at normal incidence into the top PML (1D, all air) ----
d = P.dx;
S1 = fd2_scene1d(d, 0, 1.5, 1.5);
G1 = fd2_grid(S1, w, true);
J = zeros(1, S1.Nz); J(S1.kSrc) = 1;
E1 = fd2_solve(fd2_operator(G1, ones(1, S1.Nz), w), 1i * w * kron(G1.szI(:), G1.sxI(:)) .* J(:));
q = acos(1 - (w * d)^2 / 2);           % discrete phase per cell
k = S1.kAbove;
UD = [exp(1i * q * k) exp(-1i * q * k); exp(1i * q * (k + 1)) exp(-1i * q * (k + 1))] \ [E1(k); E1(k + 1)];
Rpw = abs(UD(2) / UD(1))^2;
res(end+1, :) = {'PML reflection: plane wave at normal incidence into top PML', Rpw < 1e-6, ...
    sprintf('R = %.2e(%.1f dB)', Rpw, 10 * log10(Rpw))};

% ---- PML 1.0 um vs 1.5 um (uniform grating) ----
D = fd2_testDesigns(S0);
Ra = fd2_measure(S0, D.epsGrating, zeros(S0.nDes, 1));
Sb = fd2_scene(struct('pml_thick', 1.5));
Rb = fd2_measure(Sb, D.epsGrating, zeros(Sb.nDes, 1));
dCE = abs(Ra.CE - Rb.CE) / Ra.CE;
ok = dCE < 1e-3 && abs(Ra.R_wg - Rb.R_wg) < 1e-4 && abs(Ra.R_fib - Rb.R_fib) < 1e-4;
res(end+1, :) = {'PML thickness 1.0 -> 1.5 um convergence (uniform grating)', ok, ...
    sprintf('CE %.6e -> %.6e (rel. change %.1e); R_wg %.6f -> %.6f; R_fib %.6f -> %.6f', ...
    Ra.CE, Rb.CE, dCE, Ra.R_wg, Rb.R_wg, Ra.R_fib, Rb.R_fib)};
end
