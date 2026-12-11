function M = fd3_measureFinal(xi, lams, opt)
%FD3_MEASUREFINAL  3D measurement of the binarized design (zero damping) for the robust variants.
%   M = FD3_MEASUREFINAL(XI, LAMS, OPT) mirrors XI to the full width (half and full domain),
%   applies the conic filter, binarizes it for each robust variant (eroded / nominal / dilated,
%   thresholds P.eta_xi(c)), maps it to eps by linear permittivity interpolation with sigma = 0,
%   and runs FD3_MEASURE for each variant.
%
%   Inputs
%     XI    design variable on the y > 0 half (half and full domain), the full S.nPix array when
%           P.half_domain_y = false, or nPix(1) x 1 for a thin slice
%     LAMS  wavelengths as in FD3_MEASURE ([] = default spectrum)
%     OPT   .S        scene (default fd3_scene())
%           .P        fields overriding gcParams(); R_filter is then reset to filter_R
%           .sim, .ctx, .fibDef   passed to FD3_MEASURE; all variants share one Ctx cache
%           .corners  variant indices to measure (default 1:3); the others stay NaN
%
%   Outputs
%     M.xi_tilde     filtered design
%     M.xbin(:,:,c)  binary design on the scene pixels (1 = air)
%     M.R{c}         struct array from FD3_MEASURE
%     M.CE0(c), M.R_wg0(c), M.R_fib0(c), M.CE_wf0(c)   values at lam0 (R_fib0, CE_wf0 use the
%                    definition in M.fibDef)
%     M.bw3dB(c)     3 dB bandwidth (nm) relative to the spectrum peak, linear interpolation;
%                    NaN if a 3 dB point lies outside the spectrum (reason in M.bwNote{c})
%
%   See also FD3_MEASURE, FD3_HARDCE, GC2DMEASUREFINAL, CONICFILTER, BINARIZE, EPSINTERP.
if nargin < 3, opt = struct(); end
if nargin < 2, lams = []; end
P = gcParams();
if isfield(opt, 'P'), fn = fieldnames(opt.P); for q = 1:numel(fn), P.(fn{q}) = opt.P.(fn{q}); end, P.R_filter = P.filter_R; end
if isfield(opt, 'S'), S = opt.S; else, S = fd3_scene(); end
corners = 1:3; if isfield(opt, 'corners'), corners = opt.corners; end
if S.per(2)
    mode = 'slice'; xiF = xi(:);
elseif S.half
    assert(~isfield(P, 'half_domain_y') || logical(P.half_domain_y), ...
        'fd3_measureFinal: P.half_domain_y must not be false when S.half = true');
    mode = 'half'; nh = S.nPix(2);
    assert(isequal(size(xi), [S.nPix(1) nh]), 'fd3_measureFinal: xi must be %d x %d (y > 0 half only)', S.nPix(1), nh);
    xiF = [fliplr(xi), xi];
elseif isfield(P, 'half_domain_y') && ~logical(P.half_domain_y)
    mode = 'full_asym';
    assert(isequal(size(xi), S.nPix), 'fd3_measureFinal: with half_domain_y = false xi must be %d x %d (S.nPix)', S.nPix(1), S.nPix(2));
    xiF = xi;
else
    mode = 'full'; nh = S.nPix(2) / 2;
    assert(isequal(size(xi), [S.nPix(1) nh]), 'fd3_measureFinal: xi must be %d x %d (y > 0 half only)', S.nPix(1), nh);
    xiF = [fliplr(xi), xi];
end
xt = conicFilter(xiF, P.R_filter, P.pixel);
M.xi_tilde = xt;
mo = struct();
for f = {'sim', 'ctx', 'fibDef'}, if isfield(opt, f{1}), mo.(f{1}) = opt.(f{1}); end, end
M.CE0 = nan(1, 3); M.R_wg0 = nan(1, 3); M.R_fib0 = nan(1, 3); M.CE_wf0 = nan(1, 3);
M.bw3dB = nan(1, 3); M.bwNote = cell(1, 3); M.R = cell(1, 3);
for c = corners
    xb = binarize(xt, P.eta_xi(c));
    epsF = epsInterp(xb, P.eps_si, P.eps_air);
    epsPix = fd3_halfMap('pick', epsF, mode);
    M.xbin(:, :, c) = fd3_halfMap('pick', xb, mode);
    R = fd3_measure(S, epsPix, zeros(size(epsPix)), lams, mo);
    M.R{c} = R;
    M.CE0(c) = R(1).CE; M.R_wg0(c) = R(1).R_wg; M.R_fib0(c) = R(1).R_fib; M.CE_wf0(c) = R(1).CE_wf;
    M.fibDef = R(1).fibDef;
    [lamS, ix] = sort([R.lam]); ce = [R.CE];
    [M.bw3dB(c), M.bwNote{c}] = bandwidth3dB(lamS, ce(ix));
end
end

function [bw, note] = bandwidth3dB(lam, ce)
% Full width (nm) where ce falls to half its peak on each side, by linear interpolation.
% lam must be sorted.
[pk, ip] = max(ce);
half = pk / 2;
iL = find(ce(1:ip) < half, 1, 'last');
iR = ip - 1 + find(ce(ip:end) < half, 1, 'first');
if isempty(iL) || isempty(iR)
    bw = NaN; note = '3 dB point outside the spectrum range';
    return
end
lL = interp1(ce(iL:iL + 1), lam(iL:iL + 1), half);
lR = interp1(ce(iR - 1:iR), lam(iR - 1:iR), half);
bw = (lR - lL) * 1000;
note = sprintf('peak %.4f at %.1f nm', pk, lam(ip) * 1000);
end
