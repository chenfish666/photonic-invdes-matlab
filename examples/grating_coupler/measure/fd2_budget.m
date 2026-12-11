function B = fd2_budget(S, C, E, epsc)
%FD2_BUDGET  Power budget of the 2D fiber-excited solution.
%   B = FD2_BUDGET(S, C, E, EPSC) splits the incident power C.Pin using a flux box (columns
%   C.boxCols, rows cutB+1..kRef) for the solution E with complex permittivity map EPSC
%   (S.Nx-by-S.Nz). The source row kSrc divides the box: the lower half
%   (rows cutB+1..kSrc-1) uses the total field E, the upper half (rows kSrc..kRef, all air) the
%   scattered field Es = E - C.E0.
%
%   Fields (fractions of Pin)
%     .wg     modal overlap with the -x TE0 mode at fd2_x_mon
%     .up     +z flux of Es through the top plane (rows kRef/kRef+1)
%     .down   -z flux of E through the substrate plane (fd2_z_subpl below the BOX)
%     .side   outward flux through the left/right faces (E below, Es above) minus wg, the
%             guided power crossing the left face; parts in .side_leftNonGuided,
%             .side_right, .side_leftUpper
%     .abs    (omega/2) sum Im(eps_c) |E|^2 dA over the lower half
%     .sum, .closure = 1 - sum
%     .identLow  Pcut - (down + sides(lower) + abs), Pcut = -z flux of E below the source row
%     .identUp   Pup(Es) - (up + sides(upper)), Pup(Es) = +z flux of Es on the same plane
%     .X         cross term of incident and reflected waves on that plane,
%                X = Pcut - (Pin - Pup(Es))
%   closure = identLow + identUp - X. See docs/theory.md.
%
%   See also FD3_BUDGET, FD2_FLUX, FD2_ETA.
w = C.omega;
E = E(:); Es = E - C.E0;
cols = C.boxCols;
low = (S.cutB + 1:S.kSrc - 1)';
up = (S.kSrc:S.kRef)';
f = @(F, dir, c, span) fd2_flux(F, S, w, dir, c, span);

down = -f(E, 'z', S.cutB, cols);
leftLow = -f(E, 'x', S.cutL, low);
rightLow = f(E, 'x', S.cutR, low);
Eg = reshape(E, S.Nx, S.Nz);
ab = (w / 2) * sum(sum(imag(epsc(cols, low)) .* abs(Eg(cols, low)).^2)) * S.dx * S.dz;
Pcut = -f(E, 'z', S.kSrc - 1, cols);

upTop = f(Es, 'z', S.kRef, cols);
leftUp = -f(Es, 'x', S.cutL, up);
rightUp = f(Es, 'x', S.cutR, up);
upCut = f(Es, 'z', S.kSrc - 1, cols);

wg = fd2_eta(C.monWg, E);
Pin = C.Pin;
B.wg = wg / Pin;
B.up = upTop / Pin;
B.down = down / Pin;
B.side = (leftLow - wg + rightLow + leftUp + rightUp) / Pin;
B.side_leftNonGuided = (leftLow - wg) / Pin;
B.side_right = (rightLow + rightUp) / Pin;
B.side_leftUpper = leftUp / Pin;
B.abs = ab / Pin;
B.sum = B.wg + B.up + B.down + B.side + B.abs;
B.closure = 1 - B.sum;
B.identLow = (Pcut - (down + leftLow + rightLow + ab)) / Pin;
B.identUp = (upCut - (upTop + leftUp + rightUp)) / Pin;
B.X = (Pcut - (Pin - upCut)) / Pin;
end
