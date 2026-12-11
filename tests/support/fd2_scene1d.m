function S = fd2_scene1d(d, slab, airBelow, airAbove)
%FD2_SCENE1D  1D test box (x periodic, Nx = 1) for normal-incidence plane-wave checks.
%   S = FD2_SCENE1D(D, SLAB, AIRBELOW, AIRABOVE) stacks, bottom to top:
%   PML | air AIRBELOW | slab SLAB | air AIRABOVE | PML, with grid step D.
%   All lengths in um; SLAB must be a multiple of D, SLAB = 0 means no slab.
%   Used for analytic slab and PML reflection checks.
P = gcParams();
S.P = P; S.dx = d; S.dz = d; S.Nx = 1;
S.nP = round(P.fd2_pml_thick / d);
nb = round(airBelow / d); ns = round(slab / d); na = round(airAbove / d);
assert(abs(ns * d - slab) < 1e-9);
S.Nz = 2 * S.nP + nb + ns + na;
S.kSlab = (S.nP + nb + 1:S.nP + nb + ns)';
S.kSrc = S.nP + nb + ns + round(na / 2);
S.kBelow = S.nP + round(nb / 2);          % transmission monitor, between rows kBelow and kBelow+1
S.kAbove = S.kSrc + round(na / 4);         % reflection monitor
end
