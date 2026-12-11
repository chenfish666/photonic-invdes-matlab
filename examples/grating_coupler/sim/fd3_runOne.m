function out = fd3_runOne(S, mat, kind, Ctx, opt)
%FD3_RUNONE  One grating-coupler simulation with the matching source and monitors.
%   OUT = FD3_RUNONE(S, MAT, KIND, CTX, OPT) runs one of four simulation kinds:
%     'fwd'  fiber excitation (forward): design-region fields (lam0), modal-overlap and scan
%            planes, reflection plane, incident-power plane, power-budget planes
%     'adj'  waveguide-port mode excitation (adjoint): design-region fields (lam0),
%            waveguide-reflection plane, reflection plane
%     'E0'   vacuum, fiber excitation (cached reference): incident-power planes, reflection plane,
%            upper side faces
%     'W0'   straight waveguide, waveguide-port excitation (cached reference):
%            waveguide-reflection plane (leakage), downstream plane (injected power)
%   'fwd', 'adj' and 'E0' also record Ey on the source plane (Ctx.M.srcE).
%
%   CTX is the output of fd3_context (uses .M, .srcAdj and, if present, .srcFib). OPT is passed to fd3_simulate
%   (.tau, .tol, ...); OPT.wantDesign records the design-region fields (default true for fwd/adj).
%   OUT.R is the fd3_simulate output, OUT.M the monitor set with slots filled, OUT.des the slots
%   and boxes of the design-region monitors.
if nargin < 5, opt = struct(); end
M = Ctx.M;
mons = [];
wantDesign = any(strcmp(kind, {'fwd', 'adj'}));
if isfield(opt, 'wantDesign'), wantDesign = opt.wantDesign; opt = rmfield(opt, 'wantDesign'); end
switch kind
    case 'fwd'
        src = fiber(S, Ctx);
        names = {'mon', 'top', 'pin', 'bot'};
    case 'adj'
        src = Ctx.srcAdj;
        names = {'ref', 'top'};
    case 'E0'
        src = fiber(S, Ctx);
        names = {'pin', 'pinAll', 'top'};
    case 'W0'
        src = Ctx.srcAdj;
        names = {'ref', 'down'};
    otherwise
        error('fd3_runOne: unknown kind %s', kind);
end
for q = 1:numel(names)
    [mons, M.(names{q})] = fd3_addMon(mons, M.(names{q}));
end
% Source-plane Ey (fiber-source box, spectrum) for fwd, adj, E0, if Ctx.M defines srcE
if isfield(M, 'srcE') && any(strcmp(kind, {'fwd', 'adj', 'E0'}))
    [mons, M.srcE] = fd3_addMon(mons, M.srcE);
end
if strcmp(kind, 'fwd')
    for q = 1:numel(M.scan), [mons, M.scan(q)] = fd3_addMon(mons, M.scan(q)); end
end
if any(strcmp(kind, {'fwd', 'E0'}))
    for q = 1:numel(M.sides)
        if strcmp(kind, 'E0') && strcmp(M.sides(q).part, 'lo'), continue; end
        [mons, M.sides(q).pm] = fd3_addMon(mons, M.sides(q).pm);
    end
end
des = [];
if wantDesign
    B = mat.edgeBox;
    for c = 1:3
        [mons, d] = fd3_addMon(mons, struct('comp', c, 'box', B{c}, 'omega', M.w0));
        des.slot(c) = d.slot; des.box{c} = B{c};
    end
end
out.R = fd3_simulate(S, mat, src, mons, opt);
out.M = M; out.des = des; out.kind = kind;
end

function src = fiber(S, Ctx)
if isfield(Ctx, 'srcFib'), src = Ctx.srcFib; else, src = fd3_src('fiber', S); end
end
