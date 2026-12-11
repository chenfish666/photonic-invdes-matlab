function b = fd2_portSource(S, A, M, iPort, omega)
%FD2_PORTSOURCE  One-directional waveguide mode source (discrete total-field/scattered-field).
%   B = FD2_PORTSOURCE(S, A, M, IPORT, OMEGA) returns the right-hand side that launches the
%   discrete mode M (FD2_SLABMODE) toward +x at column IPORT:
%     b = A (Q f) - Q (A f),   f = phi(z) exp(i beta (x - x_iPort)),   Q = 1 on columns >= iPort
%   b is nonzero only on columns iPort-1 and iPort. Solving A E = b gives incident mode plus
%   scattered field for columns >= iPort and only the scattered (reflected) field to the left.
%   The injected power equals the mode power Pm of FD2_MONITOR for the same phi and beta.
%   OMEGA is unused.
%
%   See also FD2_SLABMODE, FD2_MONITOR.
Nx = S.Nx; Nz = S.Nz;
cols = iPort - 2:iPort + 2;
F = zeros(Nx, Nz);
F(cols, :) = exp(1i * M.beta * (S.xs(cols) - S.xs(iPort))) * M.phi.';
Q = zeros(Nx, Nz); Q(iPort:end, :) = 1;
f = F(:); q = Q(:);
b = A * (q .* f) - q .* (A * f);
keep = false(Nx, Nz); keep(iPort - 1:iPort, :) = true;
b(~keep(:)) = 0;
end
