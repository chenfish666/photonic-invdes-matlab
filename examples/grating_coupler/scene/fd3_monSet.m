function M = fd3_monSet(S, lams, win)
%FD3_MONSET  Named plane monitors of a scene.
%   M = FD3_MONSET(S, LAMS, WIN) defines the monitor planes of scene S. LAMS: wavelengths
%   (LAMS(1) = lam0); WIN: mode window
%   [j0 j1 k0 k1]. "spectrum" = all LAMS, "lam0" = LAMS(1).
%     M.mon      modal-overlap plane x = iMon, mode window, spectrum
%     M.scan(q)  scan planes x = iMonScan(q), mode window, lam0
%     M.ref      reflection-into-waveguide plane x = iWgref, mode window, spectrum
%     M.down     downstream plane x = iFluxR, mode window, spectrum (injected power in W0)
%     M.top      reflection plane z = kRefl over the power-budget box cross-section, spectrum
%     M.pin      incident-power plane z = kPin over the box cross-section, spectrum
%     M.pinAll   z = kPin over the whole non-PML xy area, spectrum (recorded in E0 only)
%     M.bot      substrate plane z = kSub over the box cross-section, lam0
%     M.sides    box side faces {x = iFluxL, x = iFluxR, y = jFluxS (half domain) or both y faces
%                (full domain)} x {lower kSub..kPin, upper kPin..kRefl}, lam0; fields .pm,
%                .out (outward direction +1/-1), .part ('lo'/'hi'), .name
%     M.w        angular frequencies of the spectrum; M.w0 = M.w(1)
w = 2 * pi ./ lams(:)'; w0 = w(1);
M.w = w; M.w0 = w0; M.lams = lams(:)';
mk = @(a, p, rb, rc, om) fd3_planeMon('make', S, a, p, rb, rc, om);
M.mon = mk(1, S.iMon, win(1:2), win(3:4), w);
for q = 1:numel(S.iMonScan)
    M.scan(q) = mk(1, S.iMonScan(q), win(1:2), win(3:4), w0); %#ok<AGROW>
end
M.ref = mk(1, S.iWgref, win(1:2), win(3:4), w);
M.down = mk(1, S.iFluxR, win(1:2), win(3:4), w);
bx = [S.iFluxL S.iFluxR]; by = [S.jFlux0 S.jFlux1];
% z-normal planes: tangential (b, c) = (x, y)
M.top = mk(3, S.kRefl, bx, by, w);
M.pin = mk(3, S.kPin, bx, by, w);
M.pinAll = mk(3, S.kPin, S.inX, S.inY, w);
M.bot = mk(3, S.kSub, bx, by, w0);
lo = [S.kSub S.kPin]; hi = [S.kPin S.kRefl];
k = 0;
% x-normal planes: tangential (b, c) = (y, z)
for side = [-1 1]
    if side < 0, p = S.iFluxL; nm = 'x-'; else, p = S.iFluxR; nm = 'x+'; end
    for part = {'lo', 'hi'}
        if strcmp(part{1}, 'lo'), rz = lo; else, rz = hi; end
        k = k + 1;
        M.sides(k) = struct('pm', mk(1, p, by, rz, w0), 'out', side, 'part', part{1}, 'name', nm);
    end
end
% y-normal planes: tangential (b, c) = (z, x)
if ~S.per(2)
    ys = S.jFluxS; sg = 1; nmy = {'y+'};
    if ~S.half, ys = [S.jFlux0 S.jFluxS]; sg = [-1 1]; nmy = {'y-', 'y+'}; end
    for q = 1:numel(ys)
        for part = {'lo', 'hi'}
            if strcmp(part{1}, 'lo'), rz = lo; else, rz = hi; end
            k = k + 1;
            M.sides(k) = struct('pm', mk(2, ys(q), rz, bx, w0), 'out', sg(q), 'part', part{1}, 'name', nmy{q});
        end
    end
end
end
