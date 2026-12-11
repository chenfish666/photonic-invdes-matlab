function m = fd3_measOne(Ctx, fwd, adj, q, fibDef)
%FD3_MEASONE  Grating-coupler metrics at one wavelength from a forward and an adjoint run.
%   M = FD3_MEASONE(CTX, FWD, ADJ, Q) evaluates wavelength index Q.
%   M = FD3_MEASONE(CTX, FWD, ADJ, Q, FIBDEF) selects the fiber-side definition 'proj' | 'plane'
%   reported as M.R_fib and M.CE_wf (default fd3_params().fd3_fib_def; recorded in M.fibDef).
%   With ADJ empty the adjoint-dependent fields (CE_wf*, R_wg, b_adj) are NaN.
%   Asserts that the mode power Pm_q agrees with Ctx.Pm(q) to a relative 1e-12.
%
%   Outputs
%     .CE, .CE_all   eta / Pin and eta / PinAll; eta = modal overlap with the -x TE0 mode at the
%                    monitor plane; .a its complex amplitude, .Pm the mode power
%     .R_wg          |a_adj - aLeak|^2 / Pm_q / Pinj, reflection into the waveguide; a_adj from
%                    the adjoint run on adj.M.ref, aLeak = leakage of the reference run W0
%     .b_fwd, .b_adj  source-plane projections b[E], b[E_adj] (see [proj])
%
%   Fiber side, both definitions computed:
%     [plane]  R_fib_plane = eta(Es on reflection plane; Ctx.fib) / Pin,
%              CE_wf_plane = eta(E_adj on reflection plane; Ctx.fib) / Pinj,
%              conjugate overlap with the upward vacuum beam (Es = E - E0)
%     [proj]   b[F] = sum(p .* F_y) over the fiber source Ey positions on the source plane,
%              p = source profile (not conjugated)
%              R_fib_proj = |b[E] - b0|^2 / b0r^2
%              CE_wf_proj = |b[E_adj]|^2 / b0r^2 * PinAll / Pinj
%     b0r = Ctx.b0r(q) = Re(b0 conj(sJ)) / |sJ| is the radiative part of the vacuum reaction b0.
%     R_fib_projAbs and CE_wf_projAbs use |b0| instead. CE_wf_proj is normalized
%     with PinAll; its reciprocal partner is CE_all.
%     The [proj] fields are NaN if Ctx has no b0 or a run did not record the source-plane field.
%
%   See also FD3_MEASURE, FD3_PLANEMON, FD3_CONTEXT.
if nargin < 3, adj = []; end
if nargin < 4 || isempty(q), q = 1; end
if nargin < 5 || isempty(fibDef), fibDef = fd3_params().fd3_fib_def; end
assert(any(strcmp(fibDef, {'proj', 'plane'})), 'fd3_measOne: fibDef must be proj or plane (got %s)', fibDef);
o = fd3_planeMon('overlap', fd3_planeMon('fields', fwd.M.mon, fwd.R.A, q), Ctx.Mo(q).mon(1), -1);
m.CE = o{1} / Ctx.Pin(q);
m.CE_all = o{1} / Ctx.PinAll(q);
m.a = o{2};
m.Pm = o{3};
assert(abs(m.Pm - Ctx.Pm(q)) / Ctx.Pm(q) <= 1e-12, ...
    'fd3_measOne: fwd Pm differs from Ctx.Pm(%d) by %.2e (relative) > 1e-12', q, abs(m.Pm - Ctx.Pm(q)) / Ctx.Pm(q));
% ---- [plane]
Ft = fd3_planeMon('fields', fwd.M.top, fwd.R.A, q);
Fs = fd3_halfMap('subF', Ft, Ctx.E0top{q});
o = fd3_planeMon('overlap', Fs, Ctx.fib(q), +1);
m.R_fib_plane = o{1} / Ctx.Pin(q);
% ---- [proj]
hasProj = isfield(Ctx, 'b0') && isfield(fwd.M, 'srcE') && fwd.M.srcE.slot > 0;
m.R_fib_proj = NaN; m.R_fib_projAbs = NaN; m.b_fwd = NaN;
if hasProj
    p = Ctx.fibSrc.prof(:);
    m.b_fwd = sum(p .* fwd.R.A{fwd.M.srcE.slot}(:, q));
    bs = m.b_fwd - Ctx.b0(q);                       % b[E - E0] = b[E] - b0
    m.R_fib_proj = abs(bs)^2 / Ctx.b0r(q)^2;
    m.R_fib_projAbs = abs(bs / Ctx.b0(q))^2;
end
if isempty(adj)
    m.CE_wf_plane = NaN; m.CE_wf_proj = NaN; m.CE_wf_projAbs = NaN; m.b_adj = NaN;
    m.R_wg = NaN;
else
    o = fd3_planeMon('overlap', fd3_planeMon('fields', adj.M.ref, adj.R.A, q), Ctx.Mo(q).mon(1), -1);
    Pm_q = o{3};
    assert(abs(Pm_q - Ctx.Pm(q)) / Ctx.Pm(q) <= 1e-12, ...
        'fd3_measOne: Pm_q differs from Ctx.Pm(%d) by %.2e (relative) > 1e-12', q, abs(Pm_q - Ctx.Pm(q)) / Ctx.Pm(q));
    m.R_wg = abs(o{2} - Ctx.aLeak(q))^2 / Pm_q / Ctx.Pinj(q);
    o = fd3_planeMon('overlap', fd3_planeMon('fields', adj.M.top, adj.R.A, q), Ctx.fib(q), +1);
    m.CE_wf_plane = o{1} / Ctx.Pinj(q);
    m.CE_wf_proj = NaN; m.CE_wf_projAbs = NaN; m.b_adj = NaN;
    if hasProj && isfield(adj.M, 'srcE') && adj.M.srcE.slot > 0
        m.b_adj = sum(p .* adj.R.A{adj.M.srcE.slot}(:, q));
        m.CE_wf_proj = abs(m.b_adj)^2 / Ctx.b0r(q)^2 * Ctx.PinAll(q) / Ctx.Pinj(q);
        m.CE_wf_projAbs = abs(m.b_adj / Ctx.b0(q))^2 * Ctx.PinAll(q) / Ctx.Pinj(q);
    end
end
m.fibDef = fibDef;
switch fibDef
    case 'proj',  m.R_fib = m.R_fib_proj;  m.CE_wf = m.CE_wf_proj;
    case 'plane', m.R_fib = m.R_fib_plane; m.CE_wf = m.CE_wf_plane;
end
end
