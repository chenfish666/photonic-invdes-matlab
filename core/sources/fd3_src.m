function out = fd3_src(kind, S, varargin)
%FD3_SRC  Spatial profiles of FDTD sources.
%   SRC = FD3_SRC('fiber', S) returns a Jy current sheet on the plane z = S.kSrc with
%   profile exp(-((x-xc)^2 + (y-yc)^2)/w0^2), w0 = S.w0 (flat phase, normal incidence), centred
%   at x = y = 0 of the scene coordinates and covering all Ey points outside the PML. Reads S.inX,
%   S.inY, S.kSrc, S.per, S.x, S.y, S.d, S.w0. The sheet radiates half up and half down.
%
%   SRC = FD3_SRC('coef', S, C) converts overlap-functional coefficients C (FD3_PLANEMON 'coef')
%   into an adjoint or waveguide-port mode source: J = -cE/V for E components, M = +cH/V for H
%   components, V = dx*dy*dz. C(q).c is real.
%
%   The time dependence is applied in FD3_SIMULATE.
%
%   See also FD3_SIMULATE, FD3_PLANEMON.
switch kind
    case 'fiber'
        i0 = S.inX(1); i1 = S.inX(2); k = S.kSrc;
        if S.per(2)
            j0 = 1; j1 = 1; yE = 0;
        else
            j0 = S.inY(1); j1 = S.inY(2) - 1;            % Ey at y(j) + dy/2
            yE = S.y(j0:j1) + S.d(2) / 2;
        end
        xE = S.x(i0:i1);
        [X, Y] = ndgrid(xE, yE);
        if S.per(2), prof = exp(-X.^2 / S.w0^2);
        else, prof = exp(-(X.^2 + Y.^2) / S.w0^2);
        end
        out = struct('type', 'J', 'comp', 2, 'box', [i0 i1 j0 j1 k k], 'prof', prof);
    case 'coef'
        C = varargin{1};
        V = prod(S.d);
        out = struct('type', {}, 'comp', {}, 'box', {}, 'prof', {});
        mx = max(cellfun(@(c) max(abs(c(:))), {C.c}));
        for q = 1:numel(C)
            c = C(q).c;
            assert(max(abs(imag(c(:)))) <= 1e-12 * mx, 'fd3_src: adjoint source coefficients are not real');
            c = real(c);
            if C(q).comp <= 3
                out(end + 1) = struct('type', 'J', 'comp', C(q).comp, 'box', C(q).box, 'prof', -c / V); %#ok<AGROW>
            else
                out(end + 1) = struct('type', 'M', 'comp', C(q).comp - 3, 'box', C(q).box, 'prof', c / V); %#ok<AGROW>
            end
        end
    otherwise
        error('fd3_src: unknown kind %s', kind);
end
end
