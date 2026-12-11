function xbin = binarize(xt, eta)
%BINARIZE  Hard threshold of the filtered field.
%   XBIN = BINARIZE(XT, ETA) returns 1 (air) where XT > ETA and 0 (silicon) otherwise; pixels
%   exactly at ETA count as silicon. XT is the filtered field xi_tilde (xi = 1 air), ETA the
%   threshold in xi coordinates (gcParams eta_xi for the eroded, nominal and dilated
%   variants). No gradient.
%
%   See also TANHPROJECTION.
xbin = double(xt > eta);
end
