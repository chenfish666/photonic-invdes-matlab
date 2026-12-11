function [eta, a, Pm] = modeOverlap(Ea, Eb, Ha, Hb, Ema, Emb, Hma, Hmb, dA)
%MODEOVERLAP  Modal overlap efficiency on a monitor plane.
%   [ETA, A, PM] = MODEOVERLAP(EA, EB, HA, HB, EMA, EMB, HMA, HMB, DA) computes
%     eta = | SS (E x Hm* + Em* x H) . n dS |^2 / ( 8 SS Re(Em x Hm*) . n dS )
%   from the tangential components a, b of the simulated field (EA..HB) and of the target mode
%   (EMA..HMB), with a x b = n the direction of power flow. DA is the area element (line
%   element for a 2D cross-section).
%
%     a   = (1/4) sum[(Ea conj(Hmb) - Eb conj(Hma)) + (conj(Ema) Hb - conj(Emb) Ha)] dA
%     Pm  = (1/2) Re sum[Ema conj(Hmb) - Emb conj(Hma)] dA     (mode power)
%     eta = |a|^2 / Pm
%
%   Coupling efficiency = eta / (incident power).
%
%   See also FD2_ETA, FD2_MONITOR.
a = 0.25 * sum((Ea(:) .* conj(Hmb(:)) - Eb(:) .* conj(Hma(:))) ...
             + (conj(Ema(:)) .* Hb(:) - conj(Emb(:)) .* Ha(:))) * dA;
Pm = 0.5 * real(sum(Ema(:) .* conj(Hmb(:)) - Emb(:) .* conj(Hma(:)))) * dA;
eta = abs(a)^2 / Pm;
end
