function [opt, info] = fd3_wideOpt()
%FD3_WIDEOPT  Scene options for 'prodWide': production scene with a wide output waveguide.
%   [OPT, INFO] = FD3_WIDEOPT() returns OPT = struct('wg_width', W_design) for FD3_SCENE: the
%   20 nm production scene with the output waveguide as wide as the design region. Node counts
%   (826 x 376 x 387) are those of the production scene.
%
%   INFO fields: .wg_width, .halfWidth, .modeTop (top of the mode window, halfWidth + mode_margin),
%   .yb, .gapToPml (modeTop to the CPML at y = yb, um).
%
%   Checks: the half width is whole cells, the mode window ends at least 0.2 um below the CPML,
%   and the half width is smaller than the side flux plane y_fluxS.
%
%   See also FD3_SCENE, FD3_COARSEOPT.
Q = fd3_params();
opt = struct('wg_width', Q.W_design);
half = opt.wg_width / 2;
top = half + Q.fd3_mode_margin;
info = struct('wg_width', opt.wg_width, 'halfWidth', half, 'modeTop', top, 'yb', Q.lateral_half, ...
    'gapToPml', Q.lateral_half - top);
dy = Q.dx;
assert(abs(half / dy - round(half / dy)) < 1e-9, 'fd3_wideOpt: waveguide half width %g is not a multiple of the grid step %g', half, dy);
assert(info.gapToPml >= 0.2 - 1e-12, 'fd3_wideOpt: mode window top %g um, CPML at %g um: gap %g um < 0.2', ...
    top, Q.lateral_half, info.gapToPml);
assert(half < Q.fd3_y_fluxS, 'fd3_wideOpt: waveguide half width %g um is not below the side flux plane %g um', half, Q.fd3_y_fluxS);
end
