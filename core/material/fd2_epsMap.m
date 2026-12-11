function epsc = fd2_epsMap(S, epsPix, sigPix, omega)
%FD2_EPSMAP  Complex permittivity map of the 2D grid with the design pixels inserted.
%   EPSC = FD2_EPSMAP(S, EPSPIX, SIGPIX, OMEGA) fills, for each design pixel j, the whole
%   silicon layer of design column j (full etch) with eps_c = eps' + i*sigma/omega on top of
%   S.eps_bg. With exp(-i*omega*t), +i is loss. SIGPIX is a conductivity.
epsc = complex(S.eps_bg);
v = epsPix(:) + 1i * sigPix(:) / omega;
epsc(S.desIdx) = repmat(v, 1, S.nSi);
end
