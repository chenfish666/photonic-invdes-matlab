function out = fd3_plotIterCE(runDir, outBase)
%FD3_PLOTITERCE  Plot coupling efficiency versus iteration for an optimisation run.
%   OUT = FD3_PLOTITERCE(RUNDIR) saves RUNDIR/iter_ce.png and RUNDIR/iter_ce.fig.
%   OUT = FD3_PLOTITERCE(RUNDIR, OUTBASE) saves OUTBASE.png and OUTBASE.fig.
%
%   RUNDIR is either a single run directory containing iter_log.tsv, or a parent directory of
%   sub-directories stage<N>/iter_log.tsv, concatenated in numeric order with a cumulative iteration
%   axis. Lines are the in-loop CE_ero / CE_nom / CE_dil columns (CE of the gray, non-binarized
%   design); all-NaN columns are skipped.
%   If a stage's events.log has a FINAL line, its hard-threshold CE is marked at the stage's last
%   iteration.
%
%   OUT has fields png, fig, nIter, nHard.

if nargin < 2 || isempty(outBase), outBase = fullfile(runDir, 'iter_ce'); end

segs = dir(fullfile(runDir, 'stage*'));
segs = segs([segs.isdir]);
if isempty(segs)
    dirs = {runDir};
else
    num = nan(1, numel(segs));
    for q = 1:numel(segs)
        tk = regexp(segs(q).name, '^stage(\d+)', 'tokens', 'once');
        if ~isempty(tk), num(q) = str2double(tk{1}); end
    end
    keep = ~isnan(num);                       % numeric sort
    [~, ord] = sort(num(keep));
    segs = segs(keep);
    dirs = fullfile(runDir, {segs(ord).name});
end

K = []; C = zeros(0, 3); hardK = []; hardC = zeros(0, 3); offset = 0;
for i = 1:numel(dirs)
    f = fullfile(dirs{i}, 'iter_log.tsv');
    if ~isfile(f), continue; end
    T = readtable(f, 'FileType', 'text', 'Delimiter', '\t');
    if isempty(T), continue; end
    k = double(T.k);
    if ~isempty(K)                            % break the line between stages
        K = [K; NaN]; C = [C; NaN(1, 3)]; %#ok<AGROW>
    end
    K = [K; offset + k]; %#ok<AGROW>
    C = [C; double([T.CE_ero, T.CE_nom, T.CE_dil])]; %#ok<AGROW>
    ev = fullfile(dirs{i}, 'events.log');
    if isfile(ev)
        L = splitlines(fileread(ev));
        L = L(contains(L, sprintf('\tFINAL\t')));
        if ~isempty(L)
            tok = regexp(L{end}, 'k=(\d+);.*?CE=\[([^\]]+)\]', 'tokens', 'once');
            if ~isempty(tok)
                hardK(end + 1, 1) = offset + str2double(tok{1}); %#ok<AGROW>
                hardC(end + 1, :) = str2double(strsplit(strtrim(tok{2}))); %#ok<AGROW>
            end
        end
    end
    offset = offset + max(k);
end
assert(~isempty(K), 'fd3_plotIterCE:no_data', 'fd3_plotIterCE: no iter_log.tsv under %s', runDir);

fig = figure('Visible', 'off');
ax = axes(fig);
hold(ax, 'on');
names = {'ero', 'nom', 'dil'};
co = get(ax, 'ColorOrder');   % same color for a variant's line and its hard-threshold markers
h = gobjects(0); lab = {};
for c = 1:3
    if all(isnan(C(:, c))), continue; end
    h(end + 1) = plot(ax, K, C(:, c), 'Color', co(c, :)); %#ok<AGROW>
    lab{end + 1} = names{c}; %#ok<AGROW>
end
for c = 1:3
    if isempty(hardK) || all(isnan(hardC(:, c))), continue; end
    h(end + 1) = plot(ax, hardK, hardC(:, c), 'o', 'Color', co(c, :)); %#ok<AGROW>
    lab{end + 1} = [names{c} ' hard']; %#ok<AGROW>
end
hold(ax, 'off');
xlabel(ax, 'Iteration');
ylabel(ax, 'CE');
legend(ax, h, lab, 'Location', 'best');
drawnow;                                      % finish layout before export

exportgraphics(fig, [outBase '.png']);
savefig(fig, [outBase '.fig']);
close(fig);
out = struct('png', [outBase '.png'], 'fig', [outBase '.fig'], 'nIter', sum(~isnan(K)), 'nHard', numel(hardK));
end
