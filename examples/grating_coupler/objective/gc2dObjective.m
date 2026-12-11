function out = gc2dObjective(xi, beta, alpha_a, opt)
%GC2DOBJECTIVE  Robust 2D (xz cross-section) objective and adjoint gradient.
%   OUT = GC2DOBJECTIVE(XI, BETA, ALPHA_A) evaluates the coupling efficiency (CE) at lam0 for the
%   eroded, nominal and dilated variants (corner = 1, 2, 3) and returns the worst case and its
%   gradient.
%   OUT = GC2DOBJECTIVE(XI, BETA, ALPHA_A, OPT) with options:
%     .dampField  'xi_bar' (default, gcParams.damp_field) or 'xi_tilde'
%     .wantGrad   default true; false skips the adjoint right-hand side
%     .S          scene (default fd2_scene(), cached)
%     .P          parameter struct (default gcParams())
%
%   Per variant:
%     xi -> conic filter -> xi_tilde -> tanh projection (eta_xi(corner), beta) -> xi_bar
%        -> linear permittivity interpolation -> eps; damping sigma = omega0*alpha_a*x.*(1-x),
%           x = xi_bar or xi_tilde (dampField)
%        -> FDFD direct solve (fiber, waveguide-port and adjoint RHS share one factorization)
%        -> CE = modal overlap / Pin (incident power)
%   CEworst = min(CE); the gradient is that of the worst variant (a subgradient of the min).
%
%   Inputs
%     XI       nDes-by-1 design variable (xi = 0 silicon, xi = 1 air)
%     BETA     tanh projection steepness
%     ALPHA_A  artificial damping coefficient (0 = no damping)
%   Outputs
%     OUT.CE         1x3 CE per variant (eroded, nominal, dilated)
%     OUT.CEworst    min(CE); OUT.worst is its index
%     OUT.grad       nDes-by-1 dCEworst/dxi
%     OUT.gradAll    nDes-by-3 gradient of each variant
%     OUT.grayTilde  [gray fraction, 4*mean(x.*(1-x))] of xi_tilde
%     OUT.grayBar    3x2, the same two numbers for each projected field
%     OUT.R_wg       1x3 reflection into the waveguide (port excitation)
%     OUT.R_fib      1x3 reflection back into the fiber
%     OUT.resid      3x4 relative residual norm(Ax-b)/norm(b) for [fiber, port, adjoint, E0]
%     OUT.residBad   true if any residual exceeds gcParams.fd2_resid_tol
%     OUT.xi_tilde   filtered field; OUT.xi_bar nDes-by-3
%     OUT.seconds    wall time
%
%   See also DESIGNTOMATERIAL, MATERIALTODESIGNGRAD, FDFDGRADTE, WORSTCASEMIN.
persistent S0
t0 = tic;
if nargin < 4, opt = struct(); end
if isfield(opt, 'P'), P = opt.P; else, P = gcParams(); end
if isfield(opt, 'S'), S = opt.S;
else
    if isempty(S0), S0 = fd2_scene(); end
    S = S0;
end
dampField = P.damp_field;  if isfield(opt, 'dampField'), dampField = opt.dampField; end
wantGrad = true;       if isfield(opt, 'wantGrad'), wantGrad = opt.wantGrad; end
assert(numel(xi) == S.nDes, 'xi must have %d elements', S.nDes);
xi = xi(:);

C = fd2_context(S, S.lam0);
w = C.omega;
out.CE = zeros(1, 3); out.R_wg = zeros(1, 3); out.R_fib = zeros(1, 3);
out.resid = zeros(3, 4);
out.gradAll = zeros(S.nDes, 3);
out.grayBar = zeros(3, 2);
out.xi_bar = zeros(S.nDes, 3);
for c = 1:3
    [mat, cache] = designToMaterial(xi, P, c, beta, alpha_a, w, 1, dampField);
    epsc = fd2_epsMap(S, mat.eps_r, mat.sigma, w);
    A = fd2_operator(C.G, epsc, w);
    bP = fd2_portSource(S, A, C.M, S.iPort, w);
    B = [C.bFib bP];
    if wantGrad, B = [B C.monWg.cvec]; end %#ok<AGROW>
    [X, res] = fd2_solve(A, B);
    Ef = X(:, 1);
    [eta, a] = fd2_eta(C.monWg, Ef);
    out.CE(c) = eta / C.Pin;
    out.R_wg(c) = fd2_eta(C.monRef, X(:, 2)) / C.Pmode;
    out.R_fib(c) = fd2_eta(C.monG, Ef - C.E0) / C.Pin;
    out.resid(c, 1:numel(res)) = res;
    out.resid(c, 4) = C.resE0;
    if wantGrad
        Lam = X(:, 3);
        [gE, gS] = fdfdGradTE(a, Ef(S.desIdx), Lam(S.desIdx), w, C.monWg.Pm, C.Pin);
        gE = sum(gE, 2); gS = sum(gS, 2);           % sum over the cells of each pixel column
        out.gradAll(:, c) = materialToDesignGrad(gE, gS, cache);
    end
    [g1, g2] = grayFraction(mat.xi_bar);
    out.grayBar(c, :) = [g1 g2];
    out.xi_bar(:, c) = mat.xi_bar;
    out.xi_tilde = mat.xi_tilde;
end
[out.CEworst, out.worst] = worstCaseMin(out.CE);
out.grad = out.gradAll(:, out.worst);
[g1, g2] = grayFraction(out.xi_tilde);
out.grayTilde = [g1 g2];
out.residBad = any(out.resid(:) > P.fd2_resid_tol);
out.beta = beta; out.alpha_a = alpha_a; out.dampField = dampField;
out.seconds = toc(t0);
end
