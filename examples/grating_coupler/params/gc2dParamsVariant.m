function P = gc2dParamsVariant(eta_solid, filter_R)
%GC2DPARAMSVARIANT  gcParams with a different threshold set and filter radius.
%   P = GC2DPARAMSVARIANT(ETA_SOLID, FILTER_R) returns gcParams() with eta_solid (projection
%   thresholds as silicon fraction: eroded, nominal, dilated) and filter_R (conic filter radius, um)
%   replaced, and the derived fields eta_xi = 1 - eta_solid and R_filter = filter_R recomputed.
%
%   See also GCPARAMS.
P = gcParams();
P.eta_solid = eta_solid;
P.filter_R = filter_R;
P.eta_xi = 1 - P.eta_solid;
P.R_filter = P.filter_R;
end
