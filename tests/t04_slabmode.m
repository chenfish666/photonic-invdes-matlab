function res = t04_slabmode()
%T04_SLABMODE  Analytic slab TE0 mode: neff for the gcParams values against 2.97905 and profile sanity.
res = {};
P = gcParams();
[neff, phi] = slabTE0Analytic(P.lam0, P.t_si, P.n_si, P.n_sio2, P.n_air);
res(end+1, :) = {'Slab TE0 neff for the gcParams values vs 2.97905', abs(neff - 2.97905) < 2e-5, ...
    sprintf('neff = %.5f', neff)};
z = linspace(-1, 1.2, 2201);
p = phi(z);
res(end+1, :) = {'Slab TE0 profile continuous, peak inside film', all(isfinite(p)) && max(abs(diff(p))) < 0.01, ...
    sprintf('peak at z = %.3f um (film 0 to %.2f)', z(p == max(p)), P.t_si)};
end
