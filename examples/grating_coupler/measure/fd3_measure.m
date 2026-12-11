function R = fd3_measure(S, epsPix, sigPix, lams, opt)
%FD3_MEASURE  3D measurement of a fixed design over a set of wavelengths.
%   R = FD3_MEASURE(S, EPSPIX, SIGPIX, LAMS, OPT) runs one forward (fiber-excited) and one
%   adjoint (waveguide-excited) simulation and reads every wavelength from the running DFT
%   accumulators of the same pulse. Each wavelength uses its own mode, Pm, Pin, Pinj and b0
%   from FD3_CONTEXT. Returns CE, reflection into the waveguide and back into the fiber,
%   waveguide-to-fiber efficiency, power budget, monitor-plane scan and residuals.
%   FD3_MEASUREFINAL calls this once per robust variant with a binary design and zero damping
%   (SIGPIX = 0).
%
%   Inputs
%     S        scene from FD3_SCENE
%     EPSPIX   double, size S.nPix (half domain: y > 0 only), relative permittivity per pixel
%     SIGPIX   same size, conductivity sigma (1/um, c = 1)
%     LAMS     wavelengths (um); LAMS(1) must be S.lam0. Default: L = gcParams().spec_lam,
%              LAMS = [S.lam0, L(abs(L - S.lam0) > 1e-9)]
%     OPT.sim     options for FD3_SIMULATE (core, prec, useGPU); OPT.sim.prec also sets the
%                 FD3_MATERIAL precision (default double)
%     OPT.ctx     options for FD3_CONTEXT (incl. .cacheDir); OPT.ctx.sim defaults to OPT.sim
%     OPT.fibDef  'proj' | 'plane': definition used for R_fib and CE_wf
%                 (default fd3_params().fd3_fib_def)
%     OPT.keep    if true, R(1).keep holds Ctx, fwd, adj and mat
%
%   Outputs, R(q) (power ratios; denominator in parentheses)
%     .lam            LAMS(q)
%     .CE             eta / Pin     modal overlap with the -x TE0 mode at the monitor plane (fwd);
%                                   Pin through the box cross section (fd3_pin_mode = box)
%     .CE_all         eta / PinAll  same, with the incident power of the full half beam (whole
%                                   plane, PML excluded); reciprocal partner of CE_wf_proj
%     .R_wg           |a_dev - aLeak|^2 / Pm_q / Pinj   reflection into the waveguide (adj,
%                                   leakage of the reference run W0 subtracted)
%     .R_fib, .CE_wf  values of the definition selected by fibDef (recorded in .fibDef)
%     .R_fib_proj, .CE_wf_proj        projection onto the source profile [proj] (see FD3_MEASONE)
%     .R_fib_plane, .CE_wf_plane      conjugate overlap with the upward vacuum beam on the
%                                     reflection plane [plane]
%     .R_fib_projAbs, .CE_wf_projAbs  [proj] normalized by |b0|
%     .Pin .PinAll .Pmode (= Pinj) .Pm .neff .b0 .b0r .b_fwd .b_adj
%     .Prad           total radiated power from the reaction
%     .a              complex overlap amplitude at the monitor plane
%     .resid          residuals sqrt(U_end/U_max) of [fwd, adj, E0, W0]; .steps same order;
%                     .residBad = any(resid > tol)
%     .budget         q = 1 only: FD3_BUDGET
%     .scan           q = 1 only: .x (um), .CE (eta / Pin(1) on each scan plane)
%
%   See also FD3_MEASUREFINAL, FD3_MEASONE, FD3_BUDGET, FD3_CONTEXT.
if nargin < 5, opt = struct(); end
if nargin < 4 || isempty(lams)
    L = gcParams().spec_lam;
    lams = [S.lam0, L(abs(L - S.lam0) > 1e-9)];
end
lams = lams(:)';
assert(abs(lams(1) - S.lam0) < 1e-12, 'fd3_measure: lams(1) must be S.lam0');
so = struct(); if isfield(opt, 'sim'), so = opt.sim; end
co = struct(); if isfield(opt, 'ctx'), co = opt.ctx; end
if ~isfield(co, 'sim'), co.sim = so; end
co.lams = lams;
fibDef = fd3_params().fd3_fib_def; if isfield(opt, 'fibDef'), fibDef = opt.fibDef; end
prec = 'double'; if isfield(so, 'prec'), prec = so.prec; end
tol = fd3_params().fd3_resid_tol; if isfield(so, 'tol'), tol = so.tol; end

Ctx = fd3_context(S, co);
mat = fd3_material(S, epsPix, sigPix, struct('prec', prec));
fwd = fd3_runOne(S, mat, 'fwd', Ctx, so);
adj = fd3_runOne(S, mat, 'adj', Ctx, so);
resid = [fwd.R.resid, adj.R.resid, Ctx.resid];
steps = [fwd.R.steps, adj.R.steps, Ctx.steps];
for q = 1:numel(lams)
    m = fd3_measOne(Ctx, fwd, adj, q, fibDef);
    r = struct();
    r.lam = lams(q);
    r.CE = m.CE; r.CE_all = m.CE_all; r.R_wg = m.R_wg;
    r.R_fib = m.R_fib; r.CE_wf = m.CE_wf; r.fibDef = m.fibDef;
    r.R_fib_proj = m.R_fib_proj; r.CE_wf_proj = m.CE_wf_proj;
    r.R_fib_plane = m.R_fib_plane; r.CE_wf_plane = m.CE_wf_plane;
    r.R_fib_projAbs = m.R_fib_projAbs; r.CE_wf_projAbs = m.CE_wf_projAbs;
    r.a = m.a; r.Pin = Ctx.Pin(q); r.PinAll = Ctx.PinAll(q); r.Pmode = Ctx.Pinj(q); r.Pm = m.Pm;
    r.neff = Ctx.Mo(q).neff;
    r.b0 = Ctx.b0(q); r.b0r = Ctx.b0r(q); r.Prad = Ctx.Prad(q);
    r.b_fwd = m.b_fwd; r.b_adj = m.b_adj;
    r.resid = resid; r.steps = steps; r.residBad = any(resid > tol);
    r.budget = []; r.scan = [];
    if q == 1
        r.budget = fd3_budget(S, Ctx, fwd, mat);
        r.scan.x = S.x(S.iMonScan);
        r.scan.CE = zeros(1, numel(fwd.M.scan));
        for k = 1:numel(fwd.M.scan)
            o = fd3_planeMon('overlap', fd3_planeMon('fields', fwd.M.scan(k), fwd.R.A, 1), Ctx.Mo(1).mon(1), -1);
            r.scan.CE(k) = o{1} / Ctx.Pin(1);
        end
    end
    R(q) = r; %#ok<AGROW>
end
if isfield(opt, 'keep') && opt.keep          % keep Ctx and both runs
    R(1).keep = struct('Ctx', Ctx, 'fwd', fwd, 'adj', adj, 'mat', mat);
end
end
