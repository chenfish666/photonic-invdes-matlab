function [eta, a] = fd2_eta(mon, E)
%FD2_ETA  Modal overlap efficiency eta = |a|^2 / Pm of field E on monitor MON (FD2_MONITOR).
[Ea, Hb] = mon.extract(E(:));
z = zeros(size(Ea));
[eta, a] = modeOverlap(Ea, z, z, Hb, mon.Em, z, z, mon.Hmb, mon.dA);
end
