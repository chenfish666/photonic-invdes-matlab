function M = gc2dMeasureFinal(xi, lams, opt)
%GC2DMEASUREFINAL  Measure the binarized 2D design for all three robust variants.
%   M = GC2DMEASUREFINAL(XI, LAMS, OPT) applies the conic filter to XI, binarizes the result
%   at the threshold P.eta_xi(c) of each variant (eroded / nominal / dilated), maps it to
%   permittivity by linear interpolation with sigma = 0, and runs fd2_measure over LAMS.
%
%   Inputs
%     XI     nDes-by-1 unfiltered design variable
%     LAMS   wavelengths (default P.spec_lam)
%     OPT.S  scene (default fd2_scene())
%     OPT.P  parameter struct (default gcParams())
%   Outputs
%     M.xi_tilde  filtered design variable
%     M.xbin      nDes-by-3 binarized designs
%     M.R{c}      fd2_measure struct array of variant c
%     M.CE0       1-by-3 CE at the wavelength closest to P.lam0
%     M.bw3dB     1-by-3 3 dB bandwidth, nm; NaN if a half-power point lies outside LAMS
%     M.bwNote    1-by-3 cell of notes on the bandwidth
%
%   See also FD2_MEASURE, BINARIZE, CONICFILTER.
if nargin < 3, opt = struct(); end
if isfield(opt, 'P'), P = opt.P; else, P = gcParams(); end
if nargin < 2 || isempty(lams), lams = P.spec_lam; end
if isfield(opt, 'S'), S = opt.S; else, S = fd2_scene(); end
xt = conicFilter(xi(:), P.R_filter, P.pixel);
M.xi_tilde = xt;
for c = 1:3
    xb = binarize(xt, P.eta_xi(c));
    M.xbin(:, c) = xb;
    epsPix = epsInterp(xb, P.eps_si, P.eps_air);
    R = fd2_measure(S, epsPix, zeros(size(epsPix)), lams);
    M.R{c} = R;
    ce = [R.CE];
    [~, i0] = min(abs([R.lam] - P.lam0));
    M.CE0(c) = ce(i0);
    [M.bw3dB(c), M.bwNote{c}] = bandwidth3dB([R.lam], ce);
end
end

function [bw, note] = bandwidth3dB(lam, ce)
% Full width at half of the spectral peak, nm; half-power points by linear interpolation.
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
