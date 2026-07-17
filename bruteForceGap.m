function bruteForceGap(nbSetups, nbRealizations)
% BRUTEFORCEGAP  Empirical optimality-gap certification on a small instance.
%
%   BRUTEFORCEGAP(nbSetups, nbRealizations) compares the proposed scheme
%   against the EXHAUSTIVE optimum of the joint activation/association
%   problem on the small instance L = 8 (RUDURatio = 2), K = 4, Wmax = 1,
%   using the same topologies and channels (identical rng seeds and call
%   order as runULCellFreeSINRaware).
%
%   Key property exploited: the end-to-end power depends only on the
%   activation count and the link count, so all cap-feasible associations
%   can be enumerated once, sorted by ascending power, and tested for
%   Stage-2 SINR feasibility in that order -- the FIRST feasible candidate
%   is the global optimum. Moreover, only candidates strictly cheaper than
%   the proposed solution need testing: if none of them is feasible, the
%   proposed solution is certified optimal for that realization.
%
%   PREREQUISITE: run the proposed scheme on the same instance first, e.g.
%       runULCellFreeSINRaware(2, 4, 1, nbSetups, nbRealizations);
%   so that Results_k4_l8_Wmax1/ exists.
%
%   Output: per-SE summary (share of realizations where the proposed
%   solution is optimal; mean and max relative power gap), printed in a
%   sentence-ready form for the paper.
%
%   See also: runULCellFreeSINRaware, paperParams, computePowerModel

if nargin < 1 || isempty(nbSetups),       nbSetups       = 20; end
if nargin < 2 || isempty(nbRealizations), nbRealizations = 30; end

%% ------------------------- Instance (small) -----------------------------
RUDURatio = 2;
nbUEs     = 4;
Wmax      = 1;

nbDUs     = 4;
totalDUs  = nbDUs;
totalRUs  = nbDUs * RUDURatio;   % L = 8
N         = 32;
K         = nbUEs;
L         = totalRUs;
assert(K == 4 && L == 8 && Wmax == 1, ...
    'bruteForceGap is specialised for L=8, K=4, Wmax=1.');

SE_targets = 2:2:10;
maxTests   = 20000;    % per-(setup,SE) budget of feasibility tests

% Channel / physical (must match runULCellFreeSINRaware; noise in mW)
gridSize         = 200;
transmitPowerMax = 200; % mW
B                = 100e6;
NFdB             = 5;
N0dBm            = -174 + 10*log10(B) + NFdB;
noiseVar         = 10^(N0dBm/10);   % mW
shadowFadingStd  = 7.8;
ASDdeg           = 10;

PM     = paperParams(N, nbUEs);
tau_p  = PM.tau_p;
preLog = PM.preLog;
fc     = PM.fc;
hAP    = 10;
hUE    = 1.5;

resDir = sprintf('Results_k%d_l%d_Wmax%d', nbUEs, totalRUs, Wmax);
if ~exist(resDir, 'dir')
    error(['bruteForceGap: %s not found. Run ' ...
        'runULCellFreeSINRaware(2, 4, 1, %d, %d) first.'], ...
        resDir, nbSetups, nbRealizations);
end

%% ------------- Enumerate cap-feasible candidate associations ------------
% Wmax = 1: at most one active O-RU per O-DU; O-DU d owns O-RUs 2d-1, 2d
% (contiguous blocks, as produced by generateRUDUPositions). A candidate is
% a 4-tuple of nonempty cluster bitmasks over the active set A, with union
% equal to A (otherwise a cheaper candidate with a smaller A exists).
fprintf('Enumerating candidate associations (L=8, K=4, Wmax=1)...\n');
pc = sum(dec2bin(0:255) - '0', 2);   % popcount lookup for 8-bit masks

masksAll = zeros(0, K);
metaAll  = zeros(0, 2);              % [numActive numLinks]
for p1 = 0:2
 for p2 = 0:2
  for p3 = 0:2
   for p4 = 0:2
    picks = [p1 p2 p3 p4];
    A = 0;
    for d = 1:4
        if picks(d) > 0
            A = bitset(A, (d-1)*2 + picks(d));
        end
    end
    if A == 0, continue; end
    a = pc(A+1);
    members = find(bitget(A, 1:L));
    nsub = 2^a - 1;
    subMasks = zeros(nsub, 1);
    for s = 1:nsub
        m = 0;
        for b = 1:a
            if bitget(s, b), m = bitset(m, members(b)); end
        end
        subMasks(s) = m;
    end
    [i1, i2, i3, i4] = ndgrid(1:nsub);
    T = [subMasks(i1(:)), subMasks(i2(:)), subMasks(i3(:)), subMasks(i4(:))];
    U = bitor(bitor(T(:,1), T(:,2)), bitor(T(:,3), T(:,4)));
    T = T(U == A, :);                % minimal active set
    links = pc(T(:,1)+1) + pc(T(:,2)+1) + pc(T(:,3)+1) + pc(T(:,4)+1);
    masksAll = [masksAll; T];                        %#ok<AGROW>
    metaAll  = [metaAll; repmat(a, size(T,1), 1), links]; %#ok<AGROW>
   end
  end
 end
end

% Cost of each candidate from the (numActive, numLinks) power table
costTab = nan(L, K*L);
cost    = zeros(size(metaAll, 1), 1);
for i = 1:size(metaAll, 1)
    a = metaAll(i, 1); nl = metaAll(i, 2);
    if isnan(costTab(a, nl))
        PW = computePowerModel(a, nl, K, PM);
        costTab(a, nl) = PW.P_tot;
    end
    cost(i) = costTab(a, nl);
end
[cost, order] = sort(cost, 'ascend');
masksAll = masksAll(order, :);
nCand = size(masksAll, 1);
fprintf('  %d candidates enumerated.\n', nCand);

%% --------------------------- Per-setup loop -----------------------------
nSE = numel(SE_targets);
gap        = nan(nbSetups, nSE);   % relative gap (0 = proposed optimal)
certified  = false(nbSetups, nSE); % optimum certified within budget
propFeas   = false(nbSetups, nSE);

for setup = 1:nbSetups
    rng(setup);
    fprintf('Setup %d/%d\n', setup, nbSetups);

    % --- Same RNG call order as runULCellFreeSINRaware ------------------
    [RULocations, RUmapping] = generateRUDUPositions( ...
        gridSize, totalDUs, RUDURatio, totalRUs); %#ok<ASGLU>
    ueLocations = gridSize*((rand(K,1)-0.5) + 1i*(rand(K,1)-0.5));
    distToRUs = abs(repmat(RULocations,1,K) - repmat(ueLocations.',L,1));
    RUAngles  = angle(repmat(RULocations,1,K) - repmat(ueLocations.',L,1));
    d3D   = sqrt(distToRUs.^2 + (hAP-hUE).^2);
    PLdB  = 32.4 + 31.9*log10(d3D) + 20*log10(fc/1e9);
    shadowFading = shadowFadingStd * randn(L,K);
    betaNLoS     = dB2Pow(-(PLdB + shadowFading));
    R = zeros(N, N, K, L);
    for k = 1:K
        for l = 1:L
            R(:,:,k,l) = betaNLoS(l,k) * ...
                localScatteringR(N, RUAngles(l,k), ASDdeg);
        end
    end
    [H, Hest, C, ~] = generateChannels( ...
        R, noiseVar, nbRealizations, K, L, N, transmitPowerMax, tau_p);
    % ---------------------------------------------------------------------

    for idxSE = 1:nSE
        SE_req = SE_targets(idxSE);
        gamma  = 2^(SE_req / preLog) - 1;

        % Proposed solution (must have been produced by the runner)
        fname = fullfile(resDir, ...
            sprintf('CF_ORAN_split72_setup%02d_SE%d.mat', setup, SE_req));
        Pprop = inf;
        if exist(fname, 'file')
            S = load(fname, 'Res');
            Pprop = S.Res.P_tot_W;
            propFeas(setup, idxSE) = true;
        end

        % Ascending-cost scan over candidates strictly cheaper than Pprop
        nTests = 0; Popt = Pprop; done = false;
        for i = 1:nCand
            if cost(i) >= Popt - 1e-6
                done = true;   % nothing cheaper can improve: certified
                break;
            end
            if nTests >= maxTests, break; end
            serving = false(L, K);
            for k = 1:K
                serving(:, k) = bitget(masksAll(i, k), 1:L).';
            end
            nTests = nTests + 1;
            if stage2feasible(serving)
                Popt = cost(i);   % first feasible in ascending order = optimum
                done = true;
                break;
            end
        end

        if ~done
            fprintf(['  [SE=%2d] budget exhausted (%d tests): optimum not ' ...
                'certified for this realization.\n'], SE_req, nTests);
            continue;
        end
        certified(setup, idxSE) = true;

        if isinf(Pprop) && isinf(Popt)
            % both infeasible: consistent, exclude from gap statistics
            certified(setup, idxSE) = false;
        elseif isinf(Pprop) && ~isinf(Popt)
            fprintf(['  [SE=%2d] WARNING: heuristic infeasible but a feasible ' ...
                'optimum exists (%.1f W).\n'], SE_req, Popt);
            gap(setup, idxSE) = inf;
        else
            gap(setup, idxSE) = (Pprop - Popt) / Popt;
        end
    end
end

%% ------------------------------ Summary ---------------------------------
fprintf('\n================ Optimality-gap summary (L=8, K=4, Wmax=1) ================\n');
fprintf(' SE | certified | optimal-share | mean gap | max gap\n');
allGaps = [];
for idxSE = 1:nSE
    g = gap(certified(:, idxSE) & propFeas(:, idxSE), idxSE);
    if isempty(g), continue; end
    allGaps = [allGaps; g(:)]; %#ok<AGROW>
    fprintf(' %2d |    %3d    |     %5.1f%%    |  %5.2f%%  |  %5.2f%%\n', ...
        SE_targets(idxSE), numel(g), 100*mean(g < 1e-9), ...
        100*mean(g), 100*max(g));
end
if ~isempty(allGaps)
    fprintf(['\nPaper-ready: across %d certified realizations and targets ' ...
        '2-10 bit/s/Hz,\nthe proposed scheme returned the optimal ' ...
        'association in %.0f%% of the cases,\nwith a mean (maximum) power ' ...
        'gap of %.1f%% (%.1f%%).\n'], ...
        numel(allGaps), 100*mean(allGaps < 1e-9), ...
        100*mean(allGaps), 100*max(allGaps));
end

    % ---- nested Stage-2 feasibility check (same test as the runners) ----
    function feas = stage2feasible(serving)
        [mm, FF, NN] = spectralCoefficients( ...
            H, Hest, C, noiseVar, K, L, nbRealizations, N, ...
            transmitPowerMax, serving);
        Mpow = zeros(K, K);
        u    = zeros(K, 1);
        for kk = 1:K
            for jj = 1:K
                if jj ~= kk
                    Mpow(kk, jj) = -gamma * mm(kk, jj);
                else
                    Mpow(kk, kk) = (1 + gamma) * NN(kk) - gamma * mm(kk, kk);
                end
            end
            u(kk) = gamma * FF(kk);
        end
        rho = Mpow \ u;
        feas = ~(any(~isfinite(rho)) || rcond(Mpow) < 1e-10 || ...
                 any(rho < 0) || any(rho > transmitPowerMax));
    end
end
