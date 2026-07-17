function plotPaperResults()
% PLOTPAPERRESULTS  Aggregate Results_* folders and regenerate paper figures.
%
%   Scans the Results_k<K>_l<L>_Wmax<W>[_variant] directories produced by
%   runULCellFreeSINRaware / runBaselines, averages every metric over the
%   feasible setups of each (config, SE target) pair, and writes the paper
%   figures as PDFs into Figs/ plus the feasibility-vs-Wmax table as CSV.
%
%   Generated artefacts:
%     Figs/P2_Ptot_vs_SE_mean.pdf        total end-to-end power vs SE
%     Figs/P2bc_Pcomponents_vs_SE.pdf    radio / transport / cloud breakdown
%     Figs/P3_ActiveORUs_vs_SE_mean.pdf  mean number of active O-RUs
%     Figs/P4_LinksPerUE_vs_SE_mean.pdf  mean serving-cluster size per UE
%     Figs/P7_ExecTime_vs_SE_mean.pdf    total orchestration runtime
%     Figs/P7b_ExecTimeSplit.pdf         ILP solver vs MC estimation time
%     Figs/P8_Baselines_Ptot.pdf         proposed vs greedy vs transport-agnostic
%     Figs/P8b_Baselines_Feasibility.pdf feasibility comparison
%     Figs/P9_AlphaSensitivity.pdf       sensitivity to the alpha bias
%     Figs/feasibility_wmax.csv          feasible realizations per (SE, Wmax)
%
%   See also: runSims, runULCellFreeSINRaware, runBaselines

SEs      = 2:2:16;   % simulated targets (tables/diagnostics use the full set)
nbSetups = 100;
figsDir  = 'Figs';
if ~exist(figsDir, 'dir'), mkdir(figsDir); end

% Figures only show targets up to SEmaxPlot: beyond it feasibility collapses
% for every scheme, and means over the few surviving setups are not
% representative (averaging artifacts).
SEmaxPlot = 10;
ip  = SEs <= SEmaxPlot;   % plot mask
SEp = SEs(ip);

% Main configurations: (K, L, Wmax)
Ks = [4 8 12 16];
Ls = [16 36];
WmaxMain = 7;

% Same colour + marker identify the load K across densities; the line
% style alone distinguishes the density (solid: L=16, dashed: L=36).
markersK = {'o','s','^','d'};
colorsK  = lines(numel(Ks));
stylesL  = {'-','--',':','-.'};

%% ---------------- Load main curves --------------------------------------
curves = struct([]);
ci = 0;
for iL = 1:numel(Ls)
    for iK = 1:numel(Ks)
        d = sprintf('Results_k%d_l%d_Wmax%d', Ks(iK), Ls(iL), WmaxMain);
        C = loadCurve(d, SEs);
        if isempty(C), continue; end
        ci = ci + 1;
        C.label = sprintf('L=%d, K=%d', Ls(iL), Ks(iK));
        C.style = [stylesL{iL} markersK{iK}];
        C.color = colorsK(iK, :);
        if isempty(curves), curves = C; else, curves(ci) = C; end %#ok<AGROW>
    end
end
if isempty(curves)
    warning('plotPaperResults: no main Results_* folders found.');
end

%% ---------------- Fig: total power --------------------------------------
if ~isempty(curves)
    fig = newFig();
    for c = 1:numel(curves)
        plot(SEp, curves(c).Ptot(ip), curves(c).style, 'Color', curves(c).color, ...
            'LineWidth', 1.2, 'DisplayName', curves(c).label); hold on;
    end
    xlabel('SE_{req} (bit/s/Hz)'); ylabel('Mean P_{tot} (W)');
    grid on; legend('Location', 'northwest'); xlim([min(SEp) max(SEp)]);
    exportgraphics(fig, fullfile(figsDir, 'P2_Ptot_vs_SE_mean.pdf'));

    % Component breakdown (radio / cloud; the transport component follows
    % the activation count shown in P3 and is omitted for readability).
    % Restricted to the heavy-load configurations (K = 16) for readability.
    fig = newFig([700 300]);
    tl = tiledlayout(fig, 1, 2, 'Padding', 'compact', 'TileSpacing', 'compact'); %#ok<NASGU>
    comps  = {'Pradio', 'Pcloud'};
    titles = {'Radio site', 'Cloud processing'};
    heavy  = curves(endsWith({curves.label}, 'K=16'));
    if isempty(heavy), heavy = curves; end
    for p = 1:numel(comps)
        nexttile;
        for c = 1:numel(heavy)
            plot(SEp, heavy(c).(comps{p})(ip), heavy(c).style, ...
                'Color', heavy(c).color, 'LineWidth', 1.1, ...
                'DisplayName', heavy(c).label); hold on;
        end
        xlabel('SE_{req} (bit/s/Hz)'); ylabel('Mean power (W)');
        title(titles{p}); grid on; xlim([min(SEp) max(SEp)]);
        if p == 1, legend('Location', 'northwest', 'FontSize', 7); end
    end
    exportgraphics(fig, fullfile(figsDir, 'P2bc_Pcomponents_vs_SE.pdf'));

    % Active O-RUs
    fig = newFig();
    for c = 1:numel(curves)
        plot(SEp, curves(c).activeRUs(ip), curves(c).style, 'Color', curves(c).color, ...
            'LineWidth', 1.2, 'DisplayName', curves(c).label); hold on;
    end
    xlabel('SE_{req} (bit/s/Hz)'); ylabel('Mean number of active O-RUs');
    grid on; legend('Location', 'northwest'); xlim([min(SEp) max(SEp)]);
    exportgraphics(fig, fullfile(figsDir, 'P3_ActiveORUs_vs_SE_mean.pdf'));

    % Links per UE
    fig = newFig();
    for c = 1:numel(curves)
        plot(SEp, curves(c).linksPerUE(ip), curves(c).style, 'Color', curves(c).color, ...
            'LineWidth', 1.2, 'DisplayName', curves(c).label); hold on;
    end
    xlabel('SE_{req} (bit/s/Hz)'); ylabel('Mean serving O-RUs per UE');
    grid on; legend('Location', 'northwest'); xlim([min(SEp) max(SEp)]);
    exportgraphics(fig, fullfile(figsDir, 'P4_LinksPerUE_vs_SE_mean.pdf'));

    % Runtime (total) -- reported in the paper as text, kept for reference
    fig = newFig();
    for c = 1:numel(curves)
        plot(SEp, curves(c).tTot(ip), curves(c).style, 'Color', curves(c).color, ...
            'LineWidth', 1.2, 'DisplayName', curves(c).label); hold on;
    end
    xlabel('SE_{req} (bit/s/Hz)'); ylabel('Mean execution time (s)');
    grid on; legend('Location', 'northwest'); xlim([min(SEp) max(SEp)]);
    exportgraphics(fig, fullfile(figsDir, 'P7_ExecTime_vs_SE_mean.pdf'));

    % Runtime split (ILP vs Monte-Carlo estimation), representative config;
    % reported in the paper as text, kept for reference.
    rep = find(strcmp({curves.label}, 'L=36, K=16'), 1);
    if isempty(rep), rep = numel(curves); end
    fig = newFig();
    bar(SEp, [curves(rep).tIlp(ip).', curves(rep).tMc(ip).'], 'stacked');
    xlabel('SE_{req} (bit/s/Hz)'); ylabel('Mean time (s)');
    legend({'Stage-1 ILP solver', 'Monte-Carlo statistics estimation'}, ...
        'Location', 'northwest');
    title(curves(rep).label); grid on;
    exportgraphics(fig, fullfile(figsDir, 'P7b_ExecTimeSplit.pdf'));
end

%% ---------------- Feasibility vs Wmax table ------------------------------
% Densified, heavily loaded configuration (L, K) = (36, 16)
WmaxSweep = 2:9;
feasTable = nan(numel(SEs), numel(WmaxSweep));
for iw = 1:numel(WmaxSweep)
    d = sprintf('Results_k16_l36_Wmax%d', WmaxSweep(iw));
    C = loadCurve(d, SEs);
    if isempty(C), continue; end
    feasTable(:, iw) = C.nFeas(:);
end
if any(~isnan(feasTable(:)))
    T = array2table(feasTable, ...
        'VariableNames', compose('Wmax%d', WmaxSweep), ...
        'RowNames', compose('SE%d', SEs));
    disp('Feasible realizations out of 100 per (SE_req, Wmax):');
    disp(T);
    writetable(T, fullfile(figsDir, 'feasibility_wmax.csv'), ...
        'WriteRowNames', true);
end

%% ---------------- Baselines comparison -----------------------------------
% Compare the proposed scheme against two baselines: the Pruned Greedy
% diagnostic (greedy with the SAME energy-descent prune as the proposed,
% the strong greedy-family representative) and the radio-centric cap-agnostic
% baseline (noFH). The plain (unpruned) greedy is not plotted: it overlaps
% Radio-Centric at these caps, so it would only duplicate that curve.
% Shown where the per-DU cap binds; the exact paper configs are chosen from
% the exploration runs (Block 4), so several (L,Wmax) pairs are attempted.
basePairs = { ...
    struct('K',16,'L',36,'Wmax',7), struct('K',16,'L',36,'Wmax',5), ...
    struct('K',16,'L',36,'Wmax',8), struct('K',16,'L',48,'Wmax',7)};
for bp = 1:numel(basePairs)
    K = basePairs{bp}.K; L = basePairs{bp}.L; W = basePairs{bp}.Wmax;
    dProp   = sprintf('Results_k%d_l%d_Wmax%d',             K, L, W);
    Cilp    = loadCurve(dProp, SEs);
    CnoFH   = loadCurve(sprintf('Results_k%d_l%d_Wmax%d_noFH',        K, L, W), SEs);
    Cgp     = loadCurve(sprintf('Results_k%d_l%d_Wmax%d_greedyPrune', K, L, W), SEs);

    if isempty(Cilp)
        continue;   % exploration config not run; nothing to report
    end
    if isempty(CnoFH) && isempty(Cgp)
        fprintf(['[warn] P8 skipped for L=%d, K=%d, Wmax=%d: proposed results ' ...
            'found (%s) but no baseline folders (_noFH / ' ...
            '_greedyPrune). Run runBaselines(%d, %d, %d, ...) and re-plot.\n'], ...
            L, K, W, dProp, round(L/4), K, W);
        continue;
    end

    for metric = {'Ptot','nFeas'}
        m = metric{1};
        fig = newFig();
        plot(SEp, Cilp.(m)(ip), '-o', 'LineWidth', 1.3, ...
            'DisplayName', 'Proposed'); hold on;
        if ~isempty(Cgp)
            plot(SEp, Cgp.(m)(ip), '-d', 'LineWidth', 1.1, ...
                'DisplayName', 'Pruned Greedy');
        end
        if ~isempty(CnoFH)
            plot(SEp, CnoFH.(m)(ip), '-^', 'LineWidth', 1.3, ...
                'DisplayName', 'Radio-Centric');
        end
        xlabel('SE_{req} (bit/s/Hz)');
        title(sprintf('L=%d, K=%d, W_{max}=%d', L, K, W)); grid on;
        xlim([min(SEp) max(SEp)]);
        if strcmp(m, 'Ptot')
            ylabel('Mean P_{tot} (W)'); legend('Location','northwest');
            fpref = 'P8_Baselines_Ptot';
            % Green callout: proposed scheme's % power saving over ALL the
            % plotted baselines, anchored (with an oval marker around every
            % curve's point) at the SE where the mean gap is largest.
            bl = struct('y', {}, 'name', {});
            if ~isempty(Cgp)
                bl(end+1) = struct('y', Cgp.Ptot(ip), ...
                    'name', 'Pruned Greedy');             %#ok<AGROW>
            end
            if ~isempty(CnoFH)
                bl(end+1) = struct('y', CnoFH.Ptot(ip), ...
                    'name', 'Radio-Centric');             %#ok<AGROW>
            end
            annotateSaving(gca, SEp, Cilp.Ptot(ip), bl);
        else
            ylabel(sprintf('Feasible realizations (out of %d)', nbSetups));
            legend('Location','southwest'); fpref = 'P8b_Baselines_Feasibility';
        end
        exportgraphics(fig, fullfile(figsDir, ...
            sprintf('%s_L%d_K%d_Wmax%d.pdf', fpref, L, K, W)));
    end
end

if false   % (P9 alpha-sensitivity figures removed: alpha is no longer a
           %  tunable parameter; the link-quality bias is a fixed tie-break.)
end

%% ---------------- Prune / method diagnostic ------------------------------
% Per (config, SE): where does the proposed scheme's solution come from
% (ilp / greedy-anchor, with/without prune), how many O-RUs/links the prune
% removed, and how much power it saved. Feeds the paper's contribution split
% (H2: is the energy win from the prune or from the ILP/cuts?).
diagConfigs = {[16 36 7],[16 36 5],[16 36 8],[16 48 7]};
for dc = 1:numel(diagConfigs)
    K = diagConfigs{dc}(1); L = diagConfigs{dc}(2); W = diagConfigs{dc}(3);
    printPruneDiagnostic(sprintf('Results_k%d_l%d_Wmax%d', K, L, W), SEs);
    % Same diagnostic for the Pruned Greedy baseline: shows the prune
    % unblocking as M grows (blocked at M=1, consolidating from M=2 on),
    % which explains the non-monotone Pruned Greedy curve in P8.
    printPruneDiagnostic( ...
        sprintf('Results_k%d_l%d_Wmax%d_greedyPrune', K, L, W), SEs);
end

fprintf('\nplotPaperResults: figures written to %s%s\n', figsDir, filesep);
end

function printPruneDiagnostic(dirname, SEs)
if ~exist(dirname, 'dir'), return; end
fprintf('\n[diag] %s\n', dirname);
fprintf('  SE | nFeas | %%prune | mean-RUpr | mean-linkpr | mean-save(W) | %%save\n');
for i = 1:numel(SEs)
    files = dir(fullfile(dirname, sprintf('*_SE%d.mat', SEs(i))));
    n = 0; nPrune = 0; sumRU = 0; sumLink = 0; sumSaveW = 0; sumSavePct = 0;
    for fIdx = 1:numel(files)
        S = load(fullfile(dirname, files(fIdx).name), 'Res');
        if ~isfield(S,'Res') || ~isfield(S.Res,'P_tot_W'), continue; end
        n = n + 1;
        if isfield(S.Res,'numPrunedRUs')
            pr = S.Res.numPrunedRUs + S.Res.numPrunedLinks;
            if pr > 0
                nPrune  = nPrune + 1;
                sumRU   = sumRU   + S.Res.numPrunedRUs;
                sumLink = sumLink + S.Res.numPrunedLinks;
                saveW   = S.Res.P_tot_before_prune_W - S.Res.P_tot_W;
                sumSaveW   = sumSaveW   + saveW;
                sumSavePct = sumSavePct + 100*saveW/max(eps,S.Res.P_tot_before_prune_W);
            end
        end
    end
    if n == 0, continue; end
    d = max(1, nPrune);
    fprintf('  %2d | %5d | %5.0f%% | %8.2f | %10.2f | %11.1f | %4.1f%%\n', ...
        SEs(i), n, 100*nPrune/n, sumRU/d, sumLink/d, sumSaveW/d, sumSavePct/d);
end
end

%% ======================= local functions =================================

function C = loadCurve(dirname, SEs)
% Average the per-setup results of one configuration over feasible setups.
C = [];
if ~exist(dirname, 'dir'), return; end

nSE = numel(SEs);
tmpl = struct('nFeas', zeros(1,nSE), 'Ptot', nan(1,nSE), ...
    'Pradio', nan(1,nSE), 'Ptransport', nan(1,nSE), 'Pcloud', nan(1,nSE), ...
    'activeRUs', nan(1,nSE), 'linksPerUE', nan(1,nSE), ...
    'tTot', nan(1,nSE), 'tIlp', nan(1,nSE), 'tMc', nan(1,nSE));

for i = 1:nSE
    files = dir(fullfile(dirname, sprintf('*_SE%d.mat', SEs(i))));
    if isempty(files), continue; end
    acc = struct('Ptot',[], 'Pradio',[], 'Ptransport',[], 'Pcloud',[], ...
        'activeRUs',[], 'linksPerUE',[], 'tTot',[], 'tIlp',[], 'tMc',[]);
    for fIdx = 1:numel(files)
        S = load(fullfile(dirname, files(fIdx).name), 'Res', 'nbUEs');
        if ~isfield(S, 'Res') || ~isfield(S.Res, 'P_tot_W'), continue; end
        acc.Ptot(end+1)       = S.Res.P_tot_W;        %#ok<AGROW>
        acc.Pradio(end+1)     = S.Res.P_radio_W;      %#ok<AGROW>
        acc.Ptransport(end+1) = S.Res.P_transport_W;  %#ok<AGROW>
        acc.Pcloud(end+1)     = S.Res.P_cloud_W;      %#ok<AGROW>
        acc.activeRUs(end+1)  = S.Res.numAP_on;       %#ok<AGROW>
        acc.linksPerUE(end+1) = S.Res.numLinks / S.nbUEs; %#ok<AGROW>
        acc.tTot(end+1)       = S.Res.execTime_s;     %#ok<AGROW>
        if isfield(S.Res, 'time_ilp_s')
            acc.tIlp(end+1) = S.Res.time_ilp_s;       %#ok<AGROW>
            acc.tMc(end+1)  = S.Res.time_mc_s;        %#ok<AGROW>
        end
    end
    tmpl.nFeas(i) = numel(acc.Ptot);
    if tmpl.nFeas(i) > 0
        tmpl.Ptot(i)       = mean(acc.Ptot);
        tmpl.Pradio(i)     = mean(acc.Pradio);
        tmpl.Ptransport(i) = mean(acc.Ptransport);
        tmpl.Pcloud(i)     = mean(acc.Pcloud);
        tmpl.activeRUs(i)  = mean(acc.activeRUs);
        tmpl.linksPerUE(i) = mean(acc.linksPerUE);
        tmpl.tTot(i)       = mean(acc.tTot);
        if ~isempty(acc.tIlp)
            tmpl.tIlp(i) = mean(acc.tIlp);
            tmpl.tMc(i)  = mean(acc.tMc);
        end
    end
end
C = tmpl;
C.label = dirname;
C.style = '-o';
end

function fig = newFig(sz)
if nargin < 1, sz = [520 360]; end
fig = figure('Color', 'w', 'Position', [100 100 sz]);
end

function annotateSaving(ax, x, yProp, baselines)
% ANNOTATESAVING  Green callout of the proposed curve's % power reduction
% over ALL baselines, anchored at the x-point of maximum mean saving. An
% oval is drawn around every curve's point at that x, making explicit the
% SE target the quoted percentages refer to.
%
%   ax        target axes (hold on assumed active)
%   x         1xN vector of x positions (SE targets)
%   yProp     1xN proposed metric (lower is better)
%   baselines struct array with fields .y (1xN) and .name (char)
%
% Saving vs baseline b at index i: 100*(b(i)-yProp(i))/b(i). The anchor is
% the index with the largest mean saving across the baselines that have
% finite data there; each baseline's saving at that anchor is listed. The
% percentages are computed from the plotted means, so they stay in sync on
% every re-run (nothing hard-coded).

x = x(:).'; yProp = yProp(:).';
nB = numel(baselines);
if nB == 0, return; end
N = numel(x);

red = nan(nB, N);
for b = 1:nB
    yb = baselines(b).y(:).';
    ok = isfinite(yb) & isfinite(yProp) & yb > 0;
    red(b, ok) = 100 * (yb(ok) - yProp(ok)) ./ yb(ok);
end

meanRed = mean(red, 1, 'omitnan');
meanRed(all(~isfinite(red), 1)) = NaN;
[bestVal, ai] = max(meanRed);
if isempty(ai) || ~isfinite(bestVal) || bestVal <= 0, return; end

xa   = x(ai);
yb_a = arrayfun(@(b) baselines(b).y(ai), 1:nB);
yAll = [yProp(ai), yb_a(isfinite(yb_a))];
yTop = max(yAll);
yBot = min(yAll);
if ~isfinite(yTop) || ~isfinite(yBot), return; end

gcol = [0 0.5 0];

% Oval enclosing every curve's point at the anchor SE
xl = xlim(ax); yl = ylim(ax);
rx = 0.028 * (xl(2) - xl(1));          % horizontal half-width
py = 0.030 * (yl(2) - yl(1));          % vertical padding
rectangle(ax, 'Position', [xa - rx, yBot - py, 2*rx, (yTop - yBot) + 2*py], ...
    'Curvature', [1 1], 'EdgeColor', gcol, 'LineWidth', 1.2);

% One text line per baseline, ordered by descending saving
[~, order] = sort(red(:, ai), 'descend', 'MissingPlacement', 'last');
lines = cell(0, 1);
for k = 1:nB
    b = order(k);
    if ~isfinite(red(b, ai)), continue; end
    lines{end+1, 1} = sprintf('%.0f%% saving over %s', ...
        red(b, ai), baselines(b).name); %#ok<AGROW>
end
if isempty(lines), return; end
lines{end+1, 1} = sprintf('(at SE_{req} = %g bit/s/Hz)', xa);

% Place the text on whichever side of the oval has more room
dx = rx + 0.02 * (xl(2) - xl(1));
if xa < mean(xl)
    xTxt = xa + dx; halign = 'left';
else
    xTxt = xa - dx; halign = 'right';
end
if strcmp(ax.YScale, 'log')
    yTxt = sqrt(yBot * yTop);
else
    yTxt = 0.5 * (yBot + yTop);
end
text(ax, xTxt, yTxt, lines, 'Color', gcol, 'FontWeight', 'bold', ...
    'HorizontalAlignment', halign, 'VerticalAlignment', 'middle', ...
    'FontSize', 8, 'Interpreter', 'tex', 'HandleVisibility', 'off');
end
