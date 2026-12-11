function g_xi = materialToDesignGrad(g_eps, g_sig, cache)
%MATERIALTODESIGNGRAD  Backward pass of DESIGNTOMATERIAL.
%   G_XI = MATERIALTODESIGNGRAD(G_EPS, G_SIG, CACHE) maps per-pixel gradients dF/d(eps_r)
%   and dF/d(sigma) to dF/d(xi) through the eps/sigma derivatives, the projection
%   derivative and the filter transpose. CACHE is the second output of DESIGNTOMATERIAL.
%   With CACHE.dampField = 'xi_tilde' the sigma term bypasses the projection derivative.
%
%   See also DESIGNTOMATERIAL.
if isfield(cache, 'dampField') && strcmp(cache.dampField, 'xi_tilde')
    g_xt = (g_eps .* cache.deps) .* cache.dxb + g_sig .* cache.dsig;
else
    g_xb = g_eps .* cache.deps + g_sig .* cache.dsig;
    g_xt = g_xb .* cache.dxb;
end
g_xi = cache.op.adj(g_xt);
end
