function [S, opt] = fd3_testScene(kind)
%FD3_TESTSCENE  Miniature grating-coupler scene for tests.
%   [S, OPT] = FD3_TESTSCENE(KIND) builds a reduced geometry (0.6 um design region, 0.3 um beam
%   waist, 0.3 um BOX) with the production grid spacing and material rule.
%
%   KIND
%     'half'      half domain (default)
%     'full'      same scene, full domain
%     'aniso'     dx = dy = 0.04, dz = 0.02
%     'anisoY'    dx = dz = 0.02, dy = 0.04
%     'wide'      output waveguide as wide as the design region (0.6 um), yb = 0.6; mode window
%                 2 cells from the PML
%     'wideFull'  full-domain version of 'wide'
%   OPT is the option struct for fd3_objective (.S, .sim, .ctx, .P).
if nargin < 1, kind = 'half'; end
g = struct('d', [0.02 0.02 0.02], 'npml', 8, 'L', 0.6, 'W', 0.6, 'wg_side', 0.5, 'right', 0.2, 'yb', 0.5, ...
    't_sub', 0.06, 't_box', 0.3, 't_si', 0.22, 'air', 0.4, 'wg_width', 0.44, 'z_src', 0.2, 'z_refl', 0.3, ...
    'z_sub', 0.04, 'x_mon', -0.5, 'x_monscan', [-0.4 -0.6], 'x_wgref', -0.66, 'x_fluxL', -0.74, ...
    'x_fluxR', 0.44, 'y_fluxS', 0.44, 'w0', 0.3, 'mode_margin', 0.26);
P = struct();
switch kind
    case 'half'
    case 'full'
        g.half = false;
    case 'aniso'
        g.d = [0.04 0.04 0.02]; g.L = 0.64; g.W = 0.64; g.wg_width = 0.48; g.wg_side = 0.48; g.yb = 0.52;
        g.x_mon = -0.52; g.x_monscan = [-0.44 -0.6]; g.x_wgref = -0.68; g.x_fluxL = -0.76; g.x_fluxR = 0.44;
        g.y_fluxS = 0.48; g.mode_margin = 0.24;
        P.pixel = 0.04;
    case 'wide'
        g.wg_width = g.W; g.yb = 0.6;
    case 'wideFull'   % full domain
        g.wg_width = g.W; g.yb = 0.6; g.half = false;
    case 'anisoY'     % only dy differs
        g.d = [0.02 0.04 0.02]; g.W = 0.64; g.yb = 0.52; g.y_fluxS = 0.48; g.wg_width = 0.48; g.mode_margin = 0.24;
    otherwise
        error('fd3_testScene: unknown kind %s', kind);
end
S = fd3_scene(g);
opt.S = S;
opt.sim = struct('tau', 2, 'tol', 1e-10, 'every', 100, 'maxSteps', 40000);
if strcmp(getenv('FD3_USE_GPU'), '1'), opt.sim.useGPU = true; end   % run on GPU (double)
opt.ctx = struct('sim', opt.sim);
if ~isempty(fieldnames(P)), opt.P = P; end
end
