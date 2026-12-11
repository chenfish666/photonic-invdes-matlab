function [xb, dxb] = tanhProjection(xt, beta, eta)
%TANHPROJECTION  Differentiable tanh projection.
%   [XB, DXB] = TANHPROJECTION(XT, BETA, ETA) returns
%     xb = [tanh(beta*eta) + tanh(beta*(xt - eta))] / [tanh(beta*eta) + tanh(beta*(1 - eta))]
%   and DXB = d(xb)/d(xt). XT is the filtered field in [0, 1], ETA the threshold (in xi
%   coordinates, see gcParams eta_xi) and BETA the steepness.
%
%   See also BINARIZE, CONICFILTER, DESIGNTOMATERIAL.
den = tanh(beta * eta) + tanh(beta * (1 - eta));
t = tanh(beta * (xt - eta));
xb = (tanh(beta * eta) + t) / den;
dxb = beta * (1 - t.^2) / den;
end
