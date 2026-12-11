function out = fd3_objective(xi, beta, alpha_a, opt)
%FD3_OBJECTIVE  3D grating-coupler objective: worst-case CE over robust variants and its gradient.
%   OUT = FD3_OBJECTIVE(XI, BETA, ALPHA_A, OPT) maps the design variable to the eroded, nominal
%   and dilated variants (corner = 1, 2, 3), runs a forward (fiber) and an adjoint (waveguide)
%   FDTD simulation for each, and returns CE = modal overlap / Pin, the worst case over the
%   variants and the adjoint gradient with respect to XI. The output fields match gc2dObjective.
%
%   Per variant: xi -> designToMaterial (conic filter, tanh projection, linear permittivity
%   interpolation, artificial damping) -> pixel eps, sigma -> fd3_material (cell -> Yee edge)
%   -> forward / adjoint runs -> fd3_measOne. Gradient: fd3_grad (edge -> cell -> pixel) ->
%   materialToDesignGrad -> folded back to the y > 0 half.
%
%   Inputs
%     XI       half-domain scene: nPix(1)-by-nPix(2), the y > 0 half (S.nPix is this size)
%              full-domain scene: also only the y > 0 half, mirrored to full width
%              thin slice (y-periodic): nPix(1)-by-1
%     BETA     tanh projection steepness
%     ALPHA_A  artificial damping coefficient
%     OPT      .S         scene (default fd3_scene())
%              .ctx       options passed to fd3_context
%              .sim       options passed to fd3_simulate
%              .dampField 'xi_bar' or 'xi_tilde', field used for artificial damping
%                         (default P.damp_field)
%              .wantGrad  compute the adjoint and gradient (default true)
%              .corners   variants to evaluate (default 1:3)
%              .P         fields overriding gcParams (e.g. pixel)
%              .keep      also return forward/adjoint runs and materials
%   Outputs (as gc2dObjective)
%     .CE .CEworst .worst .grad .gradAll .grayTilde .grayBar .R_wg .R_fib .residBad
%     .xi_tilde .xi_bar .seconds
%     .resid      3-by-2, [forward, adjoint] decay residual sqrt(U_end/Umax) per variant
%   Additional 3D outputs
%     .CE_wf      waveguide -> fiber
%     .a          complex overlap amplitude
%     .Pin .PinAll .Pm .steps .gradInfo .ctxResid
%     .residKind  'decay'
%
%   See also GC2DOBJECTIVE, DESIGNTOMATERIAL, FD3_GRAD.
t0 = tic;
if nargin < 4, opt = struct(); end
P = gcParams();
% opt.P overrides gcParams(); R_filter is then reset to filter_R.
if isfield(opt, 'P'), fn = fieldnames(opt.P); for q = 1:numel(fn), P.(fn{q}) = opt.P.(fn{q}); end, P.R_filter = P.filter_R; end
if isfield(opt, 'S'), S = opt.S; else, S = fd3_scene(); end
co = struct(); if isfield(opt, 'ctx'), co = opt.ctx; end
so = struct(); if isfield(opt, 'sim'), so = opt.sim; end
if ~isfield(co, 'sim'), co.sim = so; end
dampField = P.damp_field; if isfield(opt, 'dampField'), dampField = opt.dampField; end
wantGrad = true; if isfield(opt, 'wantGrad'), wantGrad = opt.wantGrad; end
corners = 1:3; if isfield(opt, 'corners'), corners = opt.corners; end
keep = false; if isfield(opt, 'keep'), keep = opt.keep; end
Ctx = fd3_context(S, co);
w0 = 2 * pi / S.lam0;

% Design on the y > 0 half -> full-width design
if S.per(2)
    mode = 'slice'; xiF = xi(:);
elseif S.half
    mode = 'half'; nh = S.nPix(2); assert(isequal(size(xi), [S.nPix(1) nh]), 'xi must be %d x %d', S.nPix(1), nh);
    xiF = [fliplr(xi), xi];
else
    mode = 'full'; nh = S.nPix(2) / 2; assert(isequal(size(xi), [S.nPix(1) nh]), 'xi must be %d x %d (only the y > 0 half)', S.nPix(1), nh);
    xiF = [fliplr(xi), xi];
end
toScene = @(A) fd3_halfMap('pick', A, mode);

nc = numel(corners);
out.CE = nan(1, 3); out.R_wg = nan(1, 3); out.R_fib = nan(1, 3); out.CE_wf = nan(1, 3);
out.a = nan(1, 3); out.resid = nan(3, 2); out.steps = nan(3, 2);
out.gradAll = zeros(numel(xi), 3);
out.grayBar = nan(3, 2); out.xi_bar = [];
for c = corners
    [mat, cache] = designToMaterial(xiF, P, c, beta, alpha_a, w0, 1, dampField);
    m = fd3_material(S, toScene(mat.eps_r), toScene(mat.sigma), struct('prec', getf(so, 'prec', 'double')));
    fwd = fd3_runOne(S, m, 'fwd', Ctx, so);
    out.resid(c, 1) = fwd.R.resid; out.steps(c, 1) = fwd.R.steps;
    if keep, out.fwd{c} = fwd; out.mat{c} = m; end
    adj = [];
    if wantGrad
        adj = fd3_runOne(S, m, 'adj', Ctx, so);
        out.resid(c, 2) = adj.R.resid; out.steps(c, 2) = adj.R.steps;
        if keep, out.adj{c} = adj; end
    end
    ms = fd3_measOne(Ctx, fwd, adj, 1);
    out.CE(c) = ms.CE; out.a(c) = ms.a; out.R_fib(c) = ms.R_fib;
    out.R_wg(c) = ms.R_wg; out.CE_wf(c) = ms.CE_wf;
    if wantGrad
        [gE, gS, info] = fd3_grad(S, fwd, adj, ms.a, ms.Pm, Ctx.Pin(1), m);
        out.gradInfo{c} = info;
        % Scene pixels -> full width ('half': mirrored about y = 0, each half weighted 1/2)
        gEF = fd3_halfMap('fromScene', gE, mode); gSF = fd3_halfMap('fromScene', gS, mode);
        gxF = materialToDesignGrad(gEF, gSF, cache);
        out.gradAll(:, c) = reshape(fd3_halfMap('fold', gxF, mode), [], 1);
    end
    [g1, g2] = grayFraction(mat.xi_bar);
    out.grayBar(c, :) = [g1 g2];
    out.xi_bar(:, :, c) = mat.xi_bar;
    out.xi_tilde = mat.xi_tilde;
end
[out.CEworst, out.worst] = min(out.CE(corners)); out.worst = corners(out.worst);
out.grad = reshape(out.gradAll(:, out.worst), size(xi));
[g1, g2] = grayFraction(out.xi_tilde); out.grayTilde = [g1 g2];
tol = getf(so, 'tol', fd3_params().fd3_resid_tol);
out.residBad = any(out.resid(:) > tol);
out.residKind = 'decay';
out.Pin = Ctx.Pin(1); out.PinAll = Ctx.PinAll(1); out.Pm = Ctx.Pm(1);
out.ctxResid = Ctx.resid;
out.seconds = toc(t0);
end

function v = getf(s, f, d)
if isfield(s, f), v = s.(f); else, v = d; end
end
