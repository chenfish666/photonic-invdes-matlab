function res = t15_fdAbsorption()
%T15_FDABSORPTION  Sign and balance of the artificial damping in the 2D FDFD engine.
%   RES = T15_FDABSORPTION() uses the conductivity form eps_c = eps' + i sigma/omega; with
%   exp(-i omega t), Im(eps_c) > 0 is loss. Checks
%     (a) Im(eps_c) >= 0 in every cell;  (b) absorbed power > 0;
%     (c) (omega/2) sum Im(eps_c) |E|^2 dA equals the net inflow through a box around the design
%         region.
res = {};
S = fd2_scene();
D = fd2_testDesigns(S);
P = S.P;
C = fd2_context(S, P.lam0);
w = C.omega;
[mat, ~] = designToMaterial(D.gray, P, 2, 8, 0.5, w, 1);
epsc = fd2_epsMap(S, mat.eps_r, mat.sigma, w);
A = fd2_operator(C.G, epsc, w);
[E, rs] = fd2_solve(A, C.bFib);
cols = (S.iDes(1) - 3:S.iDes(end) + 3)';
rows = (S.kSi(1) - 3:S.kSi(end) + 3)';
Eg = reshape(E, S.Nx, S.Nz);
ab = (w / 2) * sum(sum(imag(epsc(cols, rows)) .* abs(Eg(cols, rows)).^2)) * S.dx * S.dz;
inflow = fd2_flux(E, S, w, 'x', cols(1) - 1, rows) - fd2_flux(E, S, w, 'x', cols(end), rows) ...
       + fd2_flux(E, S, w, 'z', rows(1) - 1, cols) - fd2_flux(E, S, w, 'z', rows(end), cols);
mn = min(imag(epsc(:)));
rel = abs(ab - inflow) / abs(ab);
res(end+1, :) = {'Absorption: Im(eps_c) >= 0 in every cell (damping as sigma, alpha = 0.5)', mn >= 0, ...
    sprintf('min Im(eps_c) = %.3e, max = %.3e (alpha/4 = %.3f at xi_bar = 0.5)', mn, max(imag(epsc(:))), 0.5 / 4)};
res(end+1, :) = {'Absorption: absorbed power > 0', ab > 0, sprintf('absorbed / Pin = %.4e', ab / C.Pin)};
res(end+1, :) = {'Absorption: volume integral vs net inflow into design-region box', rel < 1e-8, ...
    sprintf('volume %.10e, inflow %.10e, rel. error %.1e; residual %.1e', ab, inflow, rel, rs)};
end
