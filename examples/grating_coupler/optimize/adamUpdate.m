function [x, st] = adamUpdate(x, g, st, P)
%ADAMUPDATE  One Adam ascent step (maximizes FOM), then clamps x to [0, 1].
%   [X, ST] = ADAMUPDATE(X, G, ST, P) updates X with gradient G (Kingma & Ba 2015):
%     t = t + 1
%     m = b1 m + (1 - b1) g ;  v = b2 v + (1 - b2) g.^2
%     x = x + lr * (m / (1 - b1^t)) ./ (sqrt(v / (1 - b2^t)) + eps)
%
%   ST  Adam state .m .v .t; [] on the first call starts from zero moments and t = 0
%   P   gcParams() struct; uses adam_lr, adam_beta1, adam_beta2, adam_eps
if isempty(st), st = struct('m', zeros(size(x)), 'v', zeros(size(x)), 't', 0); end
b1 = P.adam_beta1; b2 = P.adam_beta2;
st.t = st.t + 1;
st.m = b1 * st.m + (1 - b1) * g;
st.v = b2 * st.v + (1 - b2) * g.^2;
mh = st.m / (1 - b1^st.t);
vh = st.v / (1 - b2^st.t);
x = x + P.adam_lr * mh ./ (sqrt(vh) + P.adam_eps);
x = min(max(x, 0), 1);
end
