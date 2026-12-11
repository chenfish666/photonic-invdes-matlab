function D = fd2_testDesigns(S)
%FD2_TESTDESIGNS  Two fixed 1D test designs for the full-size 2D grating-coupler scene.
%   D = FD2_TESTDESIGNS(S) returns (cached per S.key):
%     D.grating     binary uniform grating xi (1 = air), 50% fill, each period air then silicon,
%                   x measured from the left edge of the design region; the period is the one in
%                   0.50:0.02:0.80 um with maximum CE at the scene wavelength, alpha_a = 0
%     D.period      selected period [um]; D.periodScan = [period, CE]
%     D.gray        gray design 0.5 + 0.35 sin(2 pi x / 0.62) + 0.1 (U - 0.5),
%                   U uniform in [0, 1) from rng(7)
%     D.epsGrating  per-pixel eps of the grating (linear permittivity interpolation)
persistent cache
if ~isempty(cache) && strcmp(cache.key, S.key), D = cache; return; end
P = S.P;
x = S.xs(S.iDes) + P.L_design / 2;          % from the left edge of the design region
per = 0.50:0.02:0.80;
ce = zeros(size(per));
for q = 1:numel(per)
    xi = gr(x, per(q));
    R = fd2_measure(S, epsInterp(xi, P.eps_si, P.eps_air), zeros(S.nDes, 1));
    ce(q) = R.CE;
end
[~, j] = max(ce);
D.period = per(j);
D.periodScan = [per(:) ce(:)];
D.grating = gr(x, D.period);
D.epsGrating = epsInterp(D.grating, P.eps_si, P.eps_air);
s = rng; rng(7);
D.gray = 0.5 + 0.35 * sin(2 * pi * x / 0.62) + 0.1 * (rand(S.nDes, 1) - 0.5);
rng(s);
D.key = S.key;
cache = D;
end

function xi = gr(x, p)
xi = double(mod(x, p) < p / 2);
end
