function R = fd2_measure(S, epsPix, sigPix, lams)
%FD2_MEASURE  Measure a fixed 2D design over a list of wavelengths.
%   R = FD2_MEASURE(S, EPSPIX, SIGPIX, LAMS) solves the scene S with per-pixel permittivity
%   EPSPIX and conductivity SIGPIX at each wavelength in LAMS (default S.lam0). Each wavelength
%   uses one LU factorization for two right-hand sides (fiber excitation and waveguide port),
%   and its own mode, incident power and vacuum reference field (fd2_context).
%
%   Outputs (struct array, one element per wavelength; all quantities are power ratios)
%     .CE      eta_wg / Pin: overlap with the -x TE0 mode at fd2_x_mon, fiber excitation
%     .R_wg    eta_ref / Pmode: reflection into the waveguide, -x TE0 overlap at fd2_x_wgref,
%              port excitation
%     .R_fib   eta_up / Pin: reflection back into the fiber, overlap of (E - E0) at fd2_z_refl
%              with the +z Gaussian mode (waist w0, flat phase), fiber excitation
%     .CE_wf   eta_up / Pmode with port excitation (waveguide -> fiber)
%     .budget  power budget (fd2_budget)
%     .resid   [fiber, port, vacuum reference] residuals
%     .lam .Pin .Pmode .neff
%
%   See also FD2_CONTEXT, FD2_BUDGET.
if nargin < 4, lams = S.lam0; end
for q = 1:numel(lams)
    C = fd2_context(S, lams(q));
    w = C.omega;
    epsc = fd2_epsMap(S, epsPix, sigPix, w);
    A = fd2_operator(C.G, epsc, w);
    bP = fd2_portSource(S, A, C.M, S.iPort, w);
    [X, res] = fd2_solve(A, [C.bFib bP]);
    Ef = X(:, 1); Ep = X(:, 2);
    r.lam = lams(q);
    r.CE = fd2_eta(C.monWg, Ef) / C.Pin;
    r.R_wg = fd2_eta(C.monRef, Ep) / C.Pmode;
    r.R_fib = fd2_eta(C.monG, Ef - C.E0) / C.Pin;
    r.CE_wf = fd2_eta(C.monG, Ep) / C.Pmode;
    r.Pin = C.Pin; r.Pmode = C.Pmode; r.neff = C.M.neff;
    r.resid = [res C.resE0];          % [fiber, port, vacuum reference]
    r.budget = fd2_budget(S, C, Ef, epsc);
    R(q) = r; %#ok<AGROW>
end
end
