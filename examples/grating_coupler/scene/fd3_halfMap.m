function out = fd3_halfMap(op, A, B)
%FD3_HALFMAP  Design-array mapping for half/full/slice scenes, and monitor-field subtraction.
%   OUT = FD3_HALFMAP('pick', A, MODE)       full-width pixels -> scene pixels ('half' keeps the
%                                            y > 0 half; other modes unchanged)
%   OUT = FD3_HALFMAP('fromScene', A, MODE)  scene-pixel gradient -> full-width gradient ('half'
%                                            mirrors and halves)
%   OUT = FD3_HALFMAP('fold', A, MODE)       full-width gradient -> design-variable gradient
%                                            ('slice' unchanged, else folded onto y > 0)
%   OUT = FD3_HALFMAP('subF', F, F0)         monitor fields F - F0 (keeps wb, wc, dA)
switch op
    case 'pick'
        switch B
            case 'half', out = A(:, size(A, 2) / 2 + 1:end);
            otherwise,   out = A;
        end
    case 'fromScene'
        % 'half': mirrored about y = 0, each half weighted 1/2.
        switch B
            case 'half', out = [fliplr(A), A] / 2;
            otherwise,   out = A;
        end
    case 'fold'
        switch B
            case 'slice', out = A;
            otherwise
                nh = size(A, 2) / 2;
                out = A(:, nh + 1:end) + fliplr(A(:, 1:nh));
        end
    case 'subF'
        out = A;
        out.Eb = A.Eb - B.Eb;
        out.Ec = A.Ec - B.Ec;
        out.Hb = A.Hb - B.Hb;
        out.Hc = A.Hc - B.Hc;
    otherwise
        error('fd3_halfMap: unknown op %s', op);
end
end
