function runBaselines(RUDURatio, nbUEs, Wmax, mode, nbSetups, nbRealizations)
% RUNBASELINES  Association baselines for the transport-aware comparison.
%
%   RUNBASELINES(RUDURatio, nbUEs, Wmax, mode) evaluates a baseline
%   clustering scheme under the same topologies, channels, SE targets and
%   node-attributed power model as runULCellFreeSINRaware (the RNG call
%   sequence is replicated so that setup `s` here uses exactly the same
%   O-RU/UE drop and channel realisations as setup `s` of the proposed
%   scheme, enabling paired comparisons).
%
%   mode:
%     'greedy' (default)  fronthaul-aware greedy top-M: each UE is served
%                         by its M strongest O-RUs (largest beta), respecting
%                         the per-DU cap Wmax greedily (an O-RU in a saturated
%                         O-DU is skipped for the next strongest candidate),
%                         with M grown until Stage-2 power feasibility holds.
%     'noFH'              radio-centric naive baseline: each UE takes its M
%                         strongest O-RUs IGNORING the cap; the cap is then
%                         repaired post-hoc (per O-DU, keep the Wmax
%                         highest-utility O-RUs), and power feasibility is
%                         checked on the clipped clusters. M is grown until
%                         a feasible clipped config is found. This exposes
%                         how transport-unaware clustering wastes activation
%                         or loses feasibility once the cap binds.
%     'greedyPrune'       the greedy association followed by the SAME
%                         energy-descent prune (pruneSolution) applied by the
%                         proposed scheme. Diagnostic that isolates how much
%                         of the proposed scheme's energy saving comes from
%                         the prune vs. from the ILP/directed cuts.
%
%   RUNBASELINES(..., mode, nbSetups, nbRealizations) overrides the
%   Monte-Carlo dimensions (defaults 100, 100) for quick runs.
%
%   Results are persisted (with the same Res field names as
%   runULCellFreeSINRaware) to
%     Results_k<K>_l<L>_Wmax<W>_<mode>/CF_ORAN_split72_setup<XX>_SE<Y>.mat
%
%   See also: runULCellFreeSINRaware, greedyAssociation, pruneSolution

clc;

if nargin < 4 || isempty(mode),           mode           = 'greedy'; end
if nargin < 5 || isempty(nbSetups),       nbSetups       = 100; end
if nargin < 6 || isempty(nbRealizations), nbRealizations = 30; end
mode = lower(mode);
assert(any(strcmp(mode, {'greedy','nofh','greedyprune'})), ...
    'runBaselines: mode must be ''greedy'', ''noFH'' or ''greedyPrune''.');
% greedyPrune = the greedy anchor followed by the SAME energy-descent prune
% used by the proposed scheme; it is the diagnostic that isolates how much of
% the proposed scheme's energy saving comes from the prune vs. the ILP/cuts.
applyPrune = strcmp(mode, 'greedyprune');

%% ----------------------------- Parameters -------------------------------
% Topology (must match runULCellFreeSINRaware)
nbDUs       = 4;
totalDUs    = 1 * nbDUs;
nbRUs       = nbDUs * RUDURatio;
totalRUs    = 1 * nbRUs;
N           = 32;

% SE target
SE_targets  = 2:2:16;
nSE         = numel(SE_targets);

% Per-UE diversity
nbServingAP_min = 1;
nbServingAP_max = totalRUs;

% Grid (m)
gridSize    = 200;

% Channel / physical (must match runULCellFreeSINRaware; noise in mW)
transmitPowerMax = 200; % mW
B                = 100e6;
NFdB             = 5;
N0dBm            = -174 + 10*log10(B) + NFdB;
noiseVar         = 10^(N0dBm/10);   % mW
shadowFadingStd  = 7.8;
ASDdeg           = 10;

PM = paperParams(N, nbUEs);
tau_p   = PM.tau_p;
preLog  = PM.preLog;
fc      = PM.fc;
hAP     = 10;
hUE     = 1.5;

modeTag = mode;
modeTag = strrep(modeTag, 'nofh', 'noFH');
modeTag = strrep(modeTag, 'greedyprune', 'greedyPrune');
outDir  = sprintf('Results_k%d_l%d_Wmax%d_%s', nbUEs, totalRUs, Wmax, modeTag);

%% =========================== Setups loop ===============================
for setup = 1:nbSetups
    rng(setup);
    fprintf("Setup: %d\n", setup);

    % --- Same RNG call order as runULCellFreeSINRaware ------------------
    [RULocations, RUmapping] = generateRUDUPositions( ...
        gridSize, totalDUs, RUDURatio, totalRUs);

    L = numel(RULocations);
    K = nbUEs;

    ueLocations = gridSize*((rand(K,1)-0.5) + 1i*(rand(K,1)-0.5));

    distToRUs = abs(repmat(RULocations,1,K) - repmat(ueLocations.',L,1));
    RUAngles  = angle(repmat(RULocations,1,K) - repmat(ueLocations.',L,1));

    d2D   = distToRUs;
    d3D   = sqrt(d2D.^2 + (hAP-hUE).^2);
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

    % Per-UE candidate ranking by large-scale fading gain
    [~, idxSort] = sort(betaNLoS, 'descend');

    for idxSE = 1:nSE
        tSE = tic;
        tMc = 0;

        SE_req = SE_targets(idxSE);
        gamma  = 2^(SE_req / preLog) - 1;

        fname = fullfile(outDir, ...
            sprintf('CF_ORAN_split72_setup%02d_SE%d.mat', setup, SE_req));
        if exist(fname, 'file')
            fprintf('[SKIP] setup=%d, SE=%d already exists. Skipping...\n', ...
                setup, SE_req);
            continue;
        end

        fprintf('\n=== [%s] SE target = %.2f (gamma=%.2f) ===\n', ...
            upper(mode), SE_req, gamma);

        Res      = struct();
        feasible = false;

        if ~strcmp(mode, 'nofh')
            % ---- Fronthaul-aware greedy: shared helper (also the anchor
            %      of the proposed scheme, so both stay identical). --------
            G = greedyAssociation(betaNLoS, idxSort, RUmapping, Wmax, ...
                H, Hest, C, noiseVar, K, L, nbRealizations, N, ...
                transmitPowerMax, gamma, preLog, nbServingAP_min, nbServingAP_max);
            tMc = tMc + G.tMc;
            if G.feasible
                servingAPs = G.servingAPs; zz_bin = G.zz_bin;
                rho = G.rho; SE_UL = G.SE_UL; Mused = G.M;
                feasible = true;

                % greedyPrune: apply the same energy-descent prune the
                % proposed scheme applies, to isolate its energy contribution.
                if applyPrune
                    pr = pruneSolution(servingAPs, zz_bin, betaNLoS, H, Hest, ...
                        C, noiseVar, K, L, nbRealizations, N, transmitPowerMax, ...
                        gamma, nbServingAP_min);
                    tMc = tMc + pr.tMc;
                    if pr.numPrunedRUs + pr.numPrunedLinks > 0
                        servingAPs = pr.servingAPs; zz_bin = pr.zz_bin;
                        rho = pr.rho;
                        tStats = tic;
                        SE_UL = preLog * spectralEfficiencies( ...
                            H, Hest, C, noiseVar, K, L, nbRealizations, N, ...
                            rho, transmitPowerMax, servingAPs);
                        tMc = tMc + toc(tStats);
                    end
                end
            end
        else
            % ---- Radio-centric: naive top-M ignoring the cap + repair ----
            for Mtry = nbServingAP_min:nbServingAP_max
                servingAPs = zeros(L, K);
                for k = 1:K
                    servingAPs(idxSort(1:min(Mtry, L), k), k) = 1;
                end
                zz_bin = double(any(servingAPs, 2));

                [servingAPs, zz_bin] = clipPerDU( ...
                    servingAPs, zz_bin, betaNLoS, RUmapping, Wmax);

                if any(sum(servingAPs, 1) < nbServingAP_min)
                    continue;   % a UE lost all its O-RUs; try a larger M
                end

                tStats = tic;
                [mm, FF, NN] = spectralCoefficients( ...
                    H, Hest, C, noiseVar, K, L, nbRealizations, N, ...
                    transmitPowerMax, servingAPs);
                tMc = tMc + toc(tStats);

                Mpow = zeros(K, K);
                u    = zeros(K, 1);
                for k = 1:K
                    for j = 1:K
                        if j ~= k
                            Mpow(k,j) = -gamma * mm(k,j);
                        else
                            Mpow(k,k) = (1 + gamma) * NN(k) - gamma * mm(k,k);
                        end
                    end
                    u(k) = gamma * FF(k);
                end

                rho = Mpow \ u;
                if any(~isfinite(rho)) || rcond(Mpow) < 1e-10 || ...
                        any(rho < 0) || any(rho > transmitPowerMax)
                    continue;   % grow M and retry
                end

                tStats = tic;
                SE_UL = preLog * spectralEfficiencies( ...
                    H, Hest, C, noiseVar, K, L, nbRealizations, N, rho, ...
                    transmitPowerMax, servingAPs);
                tMc = tMc + toc(tStats);

                Mused = Mtry; feasible = true;
                break;
            end % M loop
        end

        if feasible
            numAP_on = sum(zz_bin);
            numLinks = sum(servingAPs, 'all');
            PW = computePowerModel(numAP_on, numLinks, K, PM);

            fprintf('[%s OK] M=%d, active APs=%d, links=%d, Ptot=%.1f W\n', ...
                upper(mode), Mused, numAP_on, numLinks, PW.P_tot);

            Res.SE_req         = SE_req;
            Res.gamma          = gamma;
            Res.preLog         = preLog;
            Res.method         = mode;
            Res.M              = Mused;
            Res.servingAPs     = servingAPs;
            Res.zz_bin         = zz_bin;
            Res.rho            = rho;
            Res.SE_UL          = SE_UL;
            Res.numAP_on       = numAP_on;
            Res.numLinks       = numLinks;
            Res.nGPP           = PW.nGPP;
            Res.GOPS_RU        = PW.GOPS_RU;
            Res.GOPS_cloud     = PW.GOPS_cloud;
            Res.P_tot_W        = PW.P_tot;
            Res.P_radio_W      = PW.P_radio;
            Res.P_transport_W  = PW.P_transport;
            Res.P_cloud_W      = PW.P_cloud;
            Res.P_fixed_W      = PW.P_fixed;
            Res.time_ilp_s     = 0;      % no ILP in the baselines
            Res.time_mc_s      = tMc;
            Res.execTime_s     = toc(tSE);

            if ~exist(outDir, 'dir')
                mkdir(outDir);
            end
            save(fname, 'Res', 'SE_targets', ...
                'gridSize','nbUEs','N','transmitPowerMax', ...
                'PM','Wmax','RULocations','RUmapping','ueLocations');
        else
            fprintf('[%s] SE=%.2f not satisfied for this setup.\n', ...
                upper(mode), SE_req);
        end

    end % SE loop
end % setups

end


function [serving, zz] = clipPerDU(serving, zz, betaNLoS, RUmapping, Wmax)
% CLIPPERDU  Enforce the per-DU activation cap post-hoc: in each O-DU with
% more than Wmax active O-RUs, keep the Wmax highest-utility ones (utility =
% sum of large-scale gains over served UEs) and shut down the rest.
allDUs = unique(RUmapping);
for d = reshape(allDUs, 1, [])
    RUidx  = find(RUmapping == d);
    active = RUidx(zz(RUidx) > 0);
    if numel(active) > Wmax
        utility = sum(betaNLoS(active, :) .* serving(active, :), 2);
        [~, orderUtil] = sort(utility, 'descend');
        dropRUs = active(orderUtil(Wmax+1:end));
        zz(dropRUs)         = 0;
        serving(dropRUs, :) = 0;
    end
end
end
