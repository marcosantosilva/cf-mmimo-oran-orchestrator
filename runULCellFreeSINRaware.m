function runULCellFreeSINRaware(RUDURatio, nbUEs, Wmax, nbSetups, nbRealizations)
% RUNULCELLFREESINRAWARE  Run one SINR-aware UL Cell-Free O-RAN simulation.
%
%   RUNULCELLFREESINRAWARE(RUDURatio, nbUEs, Wmax) sweeps a list of SE
%   targets and, for each one, jointly optimises the (UE, AP) association
%   together with the per-UE power allocation under an O-RAN split-7.2
%   fronthaul cap. The MILP minimises an end-to-end power surrogate over
%   the set of candidate APs (mask); when the SINR linear system is
%   infeasible, a DIRECTED cardinality cut forces the bottleneck UE onto its
%   strongest candidate O-RU that respects the per-DU budget (injecting
%   useful signal, not a cheap shared link). Each (setup, SE) result is
%   dumped to disk.
%
%   Feasibility anchor: a fronthaul-aware greedy association (greedyAssociation)
%   is computed first and used both as the ILP warm start and as a guaranteed
%   fallback. After the cut loop, the cheaper feasible solution among
%   {ILP result, greedy anchor} is kept, so the proposed scheme dominates the
%   greedy baseline in feasibility (>= anchor) and energy (<= anchor). The
%   selected solution is finally passed through an energy-descent prune
%   (pruneSolution) that deactivates low-utility O-RUs / links while the
%   feasibility check keeps holding, removing the uniform-growth slack.
%
%   RUNULCELLFREESINRAWARE(..., nbSetups, nbRealizations) overrides the
%   Monte-Carlo dimensions (defaults 100, 100) for quick runs.
%
%   The end-to-end power model is node-attributed for split 7.2 (low-PHY
%   at the O-RU, high-PHY at the cloud GPP pool) and expressed in WATTS;
%   see paperParams / computePowerModel.
%
%   Inputs:
%     RUDURatio      - number of RUs per DU
%     nbUEs          - number of UEs (K)
%     Wmax           - fronthaul cap: max active APs per DU
%     nbSetups       - (optional) number of network drops, default 100
%     nbRealizations - (optional) small-scale realisations, default 30
%
%   Outputs: results are persisted to
%     Results_k<K>_l<L>_Wmax<W>/CF_ORAN_split72_setup<XX>_SE<Y>.mat
%
%   See also: paperParams, computePowerModel, buildBaseMILP, greedyAssociation,
%             pruneSolution,
%             generateChannels, generateRUDUPositions, localScatteringR,
%             spectralCoefficients, spectralEfficiencies, runBaselines

clc;

if nargin < 4 || isempty(nbSetups),       nbSetups       = 100; end
if nargin < 5 || isempty(nbRealizations), nbRealizations = 30; end

% Fixed tie-breaking weight favouring stronger links in the ILP link cost.
% It only breaks ties among equal-activation-count associations (P_tot
% depends on counts, not on which O-RUs), so it needs no tuning; it is kept
% internal rather than exposed as a swept parameter.
linkQualityBias = 0.6;

%% ----------------------------- Parameters -------------------------------
% Topology
nbDUs       = 4;
totalDUs    = 1 * nbDUs;
nbRUs       = nbDUs * RUDURatio;
totalRUs    = 1 * nbRUs;
N           = 32;

% SE target
SE_targets  = 2:2:16;           % can be a vector like [8 10 12 13]
nSE         = numel(SE_targets);

% Per-UE diversity
nbServingAP_min = 1;
nbServingAP_max = totalRUs;    % allow up to L APs per UE

% Search space / cuts
maxCuts     = 200000;              % maximum number of cuts per SE

% Grid (m)
gridSize    = 200;

% Channel / physical. Powers are in mW (p_max = 200 mW), so the thermal
% noise variance is kept in mW as well; using W here would inflate the
% effective SNR by ~30 dB.
transmitPowerMax = 200; % mW
B                = 100e6;
NFdB             = 5;
N0dBm            = -174 + 10*log10(B) + NFdB;   % ~ -89 dBm
noiseVar         = 10^(N0dBm/10);               % mW
shadowFadingStd  = 7.8;
ASDdeg           = 10;

% OFDM / GOPS / power-model constants (all power values in WATTS),
% node-attributed for split 7.2. See paperParams for the details and the
% literature sources of every coefficient.
PM = paperParams(N, nbUEs);

tau_p   = PM.tau_p;
preLog  = PM.preLog;            % pilot-overhead pre-log factor
fc      = PM.fc;
hAP     = 10;
hUE     = 1.5;

% Baselines live in separate _greedy/_noFH/_greedyPrune folders (runBaselines).
outDir = sprintf('Results_k%d_l%d_Wmax%d', nbUEs, totalRUs, Wmax);

%% =========================== Setups loop ===============================
for setup = 1:nbSetups
    rng(setup);
    fprintf("Setup: %d\n", setup);

    %% (1) Positioning of APs and UEs
    [RULocations, RUmapping] = generateRUDUPositions( ...
        gridSize, totalDUs, RUDURatio, totalRUs);

    L = numel(RULocations);
    K = nbUEs;

    % MILP variables x(l,k), z(l)
    nx    = L * K;
    nz    = L;
    nvars = nx + nz;

    % UEs
    ueLocations = gridSize*((rand(K,1)-0.5) + 1i*(rand(K,1)-0.5));

    % Distances / angles
    distToRUs = abs(repmat(RULocations,1,K) - repmat(ueLocations.',L,1));
    RUAngles  = angle(repmat(RULocations,1,K) - repmat(ueLocations.',L,1));

    % Pathloss + shadow
    d2D   = distToRUs;
    d3D   = sqrt(d2D.^2 + (hAP-hUE).^2);
    PLdB  = 32.4 + 31.9*log10(d3D) + 20*log10(fc/1e9);
    shadowFading = shadowFadingStd * randn(L,K);
    betaNLoS     = dB2Pow(-(PLdB + shadowFading));

    % Spatial correlation matrices R
    R = zeros(N, N, K, L);
    for k = 1:K
        for l = 1:L
            R(:,:,k,l) = betaNLoS(l,k) * ...
                localScatteringR(N, RUAngles(l,k), ASDdeg);
        end
    end

    % Channels (keep the estimation-error covariance C for the LP-MMSE combiner)
    [H, Hest, C, ~] = generateChannels( ...
        R, noiseVar, nbRealizations, K, L, N, transmitPowerMax, tau_p);

    %% (3) Beta normalization (per-UE, in the dB domain)
    % beta spans several orders of magnitude, so a global linear min-max
    % normalisation collapses ~all links to 0 and makes the alpha bias inert.
    % Normalising each UE's candidate gains in dB gives every UE a well-spread
    % [0,1] preference so the ILP actually favours its stronger links.
    betaNormMat = zeros(L, K);
    for k = 1:K
        bdB = 10*log10(betaNLoS(:,k));
        betaNormMat(:,k) = (bdB - min(bdB)) / max(eps, max(bdB) - min(bdB));
    end
    betaNorm = betaNormMat(:);

    % Sort betas (per UE)
    [~, idxSort] = sort(betaNLoS, 'descend');

    % Base MILP with the per-DU fronthaul cap enforced.
    [A_base, b_base, intcon, lb, ub_base] = buildBaseMILP( ...
        L, K, nbServingAP_min, nbServingAP_max, RUmapping, Wmax, false);

    %% (4) "SINR-aware" MILP
    for idxSE = 1:nSE
        tSE = tic;
        tIlp = 0;      % accumulated Stage-1 ILP solver time
        tMc  = 0;      % accumulated Monte-Carlo statistics-estimation time

        SE_req = SE_targets(idxSE);
        % Map the SE target into a SINR target, accounting for the pilot
        % overhead through the pre-log factor (tau_c - tau_p)/tau_c.
        gamma  = 2^(SE_req / preLog) - 1;

        % =================== CHECKPOINT: already exists? ==============
        fname  = fullfile(outDir, ...
            sprintf('CF_ORAN_split72_setup%02d_SE%d.mat', setup, SE_req));

        if exist(fname, 'file')
            fprintf('[SKIP] setup=%d, SE=%d already exists. Skipping...\n', ...
                setup, SE_req);
            continue;   % skip this SE and move to the next
        end
        % ===============================================================


        fprintf('\n=== SE target = %.2f (gamma=%.2f) ===\n', SE_req, gamma);

        ilpSol = struct('ok', false);   % ILP result holder (set on success)

        % Initial candidate mask
        candFactor    = 3;      % each UE sees up to 3*nbServingAP_max candidate APs
        topCandGrid   = min(L, candFactor * nbServingAP_max);
        Res           = struct();

        % (4.a) Beta-based candidate mask
        M = false(L,K);
        for k = 1:K
            keep = idxSort(1:topCandGrid, k);
            M(keep, k) = true;
        end
        ub_x_mask = M(:);


        % MILP assembly
        A   = A_base;
        b   = b_base;
        Aeq = [];
        beq = [];
        ub  = ub_base;

        % Permanently deactivate all links outside the top-candidate set,
        % reducing the number of binary variables the solver has to consider.
        ub(1:nx) = ub_x_mask;

        % Objective: end-to-end power surrogate (W). Each active O-RU pays
        % its radio-site, ONU, low-PHY and amortised cloud overhead cost;
        % each link pays its amortised cloud combining cost, with a fixed
        % tie-breaking bias towards strong large-scale fading links.
        f = zeros(nvars,1);
        f(nx+1:nx+nz) = PM.costPerActiveRU;

        f_link = PM.costPerLink * (1 - linkQualityBias * betaNorm);
        f(1:nx) = f_link;


        % MILP options (looser tolerances)
        optsMILP = optimoptions('intlinprog', ...
            'Display','off', ...
            'MaxTime',Inf, ...
            'RelativeGapTolerance',0.01);

        % ---------------- Feasibility anchor (fronthaul-aware greedy) ------
        % Establishes a feasible, cap-respecting association. It is used as
        % (i) the ILP warm start and (ii) the guaranteed fallback, so the
        % scheme is never worse than the greedy anchor in feasibility, and
        % never worse in energy (we keep the cheaper of {ILP, anchor}).
        anchor = greedyAssociation(betaNLoS, idxSort, RUmapping, Wmax, ...
            H, Hest, C, noiseVar, K, L, nbRealizations, N, ...
            transmitPowerMax, gamma, preLog, nbServingAP_min, nbServingAP_max);
        tMc = tMc + anchor.tMc;

        % Warm-start the ILP from the (feasible) anchor when available.
        solMILP = zeros(nvars,1);
        if anchor.feasible
            solMILP(1:nx)       = anchor.servingAPs(:);
            solMILP(nx+1:nx+nz) = anchor.zz_bin;
        end
        % -----------------------------------------------------------------
        cuts   = 0;

        while cuts <= maxCuts

            % Solve MILP (clusters + z (active APs))
            tSolver = tic;
            [solMILP, ~, exitflagMILP] = intlinprog( ...
                f, intcon, A, b, Aeq, beq, lb, ub, solMILP, optsMILP);
            tIlp = tIlp + toc(tSolver);

            if exitflagMILP <= 0
                warning('setup=%d, SE=%.2f: MILP infeasible (cuts=%d).', ...
                    setup, SE_req, cuts);
                break;
            end

            % Decode solution
            servingAPs = round(reshape(solMILP(1:nx), [L K]));
            zz_bin     = round(solMILP(nx+1:nx+nz));

            % Validation: check minimum APs per UE
            if any(sum(servingAPs,1) < nbServingAP_min)
                warning('setup=%d, SE=%.2f: association violates Nmin.', ...
                    setup, SE_req);
                break;
            end

            % --------- UL statistical coefficients (G_kj, N_k) ----------
            tStats = tic;
            [mm, FF, NN] = spectralCoefficients( ...
                H, Hest, C, noiseVar, K, L, nbRealizations, N, transmitPowerMax, servingAPs);
            tMc = tMc + toc(tStats);

            % --------------- Power linear system (SINR = gamma) ---------
            % A_lp * rho <= b_lp is still built for analysis/violation
            A_lp = gamma * mm;                 % gamma * m_kj everywhere
            for k = 1:K
                A_lp(k,k) = A_lp(k,k) - (1+gamma)*NN(k);  % subtract (1+gamma)*n_kk on the diagonal
            end
            b_lp = -gamma * FF;

            ub_lp = transmitPowerMax * ones(K,1);

            % Solve linear system Mpow * rho = u
            Mpow = zeros(K,K);
            u    = zeros(K,1);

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


            flagLP  = 1;
            rho_try = Mpow\u;

            % Validation: feasibility check
            if any(~isfinite(rho_try)) || rcond(Mpow) < 1e-10 || ...
               any(rho_try < 0) || any(rho_try > ub_lp)
                flagLP = -1;
            end

            if flagLP > 0
                % Successful ILP power allocation: record it (do NOT save
                % yet -- the anchor is compared after the loop, and the
                % cheaper feasible solution is kept).
                tStats = tic;
                SE_UL = preLog * spectralEfficiencies( ...
                    H, Hest, C, noiseVar, K, L, nbRealizations, N, rho_try, transmitPowerMax, servingAPs);
                tMc = tMc + toc(tStats);

                numAP_on = sum(zz_bin);
                numLinks = sum(servingAPs, 'all');
                PW = computePowerModel(numAP_on, numLinks, K, PM);

                fprintf('[ILP OK @ gamma=%.2f] cuts=%d, active APs=%d, links=%d, Ptot=%.1f W\n', ...
                    gamma, cuts, numAP_on, numLinks, PW.P_tot);

                ilpSol = struct('ok', true, 'servingAPs', servingAPs, ...
                    'zz_bin', zz_bin, 'rho', rho_try, 'SE_UL', SE_UL, ...
                    'numAP_on', numAP_on, 'numLinks', numLinks, 'PW', PW);
                break; % exit while cuts
            else
                % LP infeasible -> DIRECTED CARDINALITY CUT
                % Force the most-violating UE onto its strongest candidate
                % O-RU not yet serving it, restricted to O-RUs that are
                % already active or sit in an O-DU with activation budget
                % (so the cap stays satisfiable). This injects strong useful
                % signal each iteration instead of a cheap shared weak link.
                rho_ub = ub_lp;
                viol   = A_lp * rho_ub - b_lp;
                [~, order] = sort(viol, 'descend');

                % Per-O-DU active count of the current solution.
                activePerDU = accumarray(RUmapping, zz_bin, [max(RUmapping) 1]);

                addedCut = false;
                for idx2 = 1:K
                    ktry = order(idx2);
                    % Candidate O-RUs of ktry, strongest beta first, not yet serving it.
                    cand = idxSort(:, ktry);
                    cand = cand(M(cand, ktry) & servingAPs(cand, ktry) == 0);
                    lstar = 0;
                    for l = cand.'
                        d = RUmapping(l);
                        if zz_bin(l) == 1 || activePerDU(d) < Wmax
                            lstar = l; break;
                        end
                    end
                    if lstar > 0
                        % x(lstar,ktry) >= 1  ->  -x(lstar,ktry) <= -1
                        A_cut = zeros(1, nvars);
                        A_cut((ktry-1)*L + lstar) = -1;
                        A = [A; A_cut];
                        b = [b; -1];
                        fprintf('[CUT-DIR] UE %d: force O-RU %d (beta-rank strong, DU %d)\n', ...
                            ktry, lstar, RUmapping(lstar));
                        cuts     = cuts + 1;
                        addedCut = true;
                        break;
                    end
                end

                if ~addedCut
                    % No bottleneck UE can grow within the cap: hand over to
                    % the greedy anchor (chosen below).
                    break;
                else
                    continue; % loop back into while cuts with the new cut
                end
            end
        end % while cuts (the cuts <= maxCuts guard bounds the loop)

        % ------ Selection: cheaper PRUNED candidate of {ILP, anchor} ------
        % BOTH feasible candidates are passed through the energy-descent
        % prune BEFORE the comparison. Pruning only the (unpruned-)cheaper
        % candidate can invert the final ordering: the ILP solution is
        % typically tighter and less prunable, whereas the anchor's
        % uniform-M slack prunes away, so prune(anchor) may undercut the
        % pruned ILP. Selecting among pruned candidates guarantees, by
        % construction, proposed <= greedy+prune <= greedy.
        candList = {};
        if ilpSol.ok
            candList{end+1} = {'ilp', ilpSol.servingAPs, ilpSol.zz_bin, ...
                ilpSol.rho, ilpSol.SE_UL, ilpSol.PW};
        end
        if anchor.feasible
            PWa = computePowerModel(sum(anchor.zz_bin), ...
                sum(anchor.servingAPs, 'all'), K, PM);
            candList{end+1} = {'greedy-anchor', anchor.servingAPs, ...
                anchor.zz_bin, anchor.rho, anchor.SE_UL, PWa};
        end

        bestSol = [];
        for ci = 1:numel(candList)
            [nm, sAP, zzb, rhoC, SEc, PWc] = candList{ci}{:};
            P_before = PWc.P_tot;

            pr = pruneSolution(sAP, zzb, betaNLoS, H, Hest, C, ...
                noiseVar, K, L, nbRealizations, N, transmitPowerMax, gamma, ...
                nbServingAP_min);
            tMc = tMc + pr.tMc;

            nPrRU = pr.numPrunedRUs; nPrLink = pr.numPrunedLinks;
            if nPrRU + nPrLink > 0
                sAP  = pr.servingAPs;
                zzb  = pr.zz_bin;
                rhoC = pr.rho;
                SEc  = [];   % recomputed below, only for the winner
                PWc  = computePowerModel(sum(zzb), sum(sAP, 'all'), K, PM);
                nm   = [nm '+prune'];
            end

            if isempty(bestSol) || PWc.P_tot < bestSol.PW.P_tot
                bestSol = struct('name', nm, 'servingAPs', sAP, ...
                    'zz_bin', zzb, 'rho', rhoC, 'SE_UL', SEc, 'PW', PWc, ...
                    'P_before', P_before, 'nPrRU', nPrRU, 'nPrLink', nPrLink);
            end
        end

        if ~isempty(bestSol)
            if isempty(bestSol.SE_UL)
                tStats = tic;
                bestSol.SE_UL = preLog * spectralEfficiencies( ...
                    H, Hest, C, noiseVar, K, L, nbRealizations, N, ...
                    bestSol.rho, transmitPowerMax, bestSol.servingAPs);
                tMc = tMc + toc(tStats);
            end
            PW = bestSol.PW;

            fprintf(['[SE=%.2f -> %s] active APs=%d, links=%d, ' ...
                'Ptot=%.1f W (pre-prune %.1f, -%dRU/-%dlink)\n'], ...
                SE_req, bestSol.name, sum(bestSol.zz_bin), ...
                sum(bestSol.servingAPs, 'all'), PW.P_tot, ...
                bestSol.P_before, bestSol.nPrRU, bestSol.nPrLink);

            Res.SE_req             = SE_req;
            Res.gamma              = gamma;
            Res.preLog             = preLog;
            Res.method             = bestSol.name;
            Res.topCandGrid        = topCandGrid;
            Res.servingAPs         = bestSol.servingAPs;
            Res.zz_bin             = bestSol.zz_bin;
            Res.rho                = bestSol.rho;
            Res.SE_UL              = bestSol.SE_UL;
            Res.numAP_on           = sum(bestSol.zz_bin);
            Res.numLinks           = sum(bestSol.servingAPs, 'all');
            Res.numPrunedRUs       = bestSol.nPrRU;
            Res.numPrunedLinks     = bestSol.nPrLink;
            Res.P_tot_before_prune_W = bestSol.P_before;
            Res.nGPP               = PW.nGPP;
            Res.GOPS_RU            = PW.GOPS_RU;
            Res.GOPS_cloud         = PW.GOPS_cloud;
            Res.P_tot_W            = PW.P_tot;
            Res.P_radio_W          = PW.P_radio;
            Res.P_transport_W      = PW.P_transport;
            Res.P_cloud_W          = PW.P_cloud;
            Res.P_fixed_W          = PW.P_fixed;
            Res.time_ilp_s         = tIlp;
            Res.time_mc_s          = tMc;
            Res.execTime_s         = toc(tSE);

            if ~exist(outDir, 'dir')
                mkdir(outDir);
            end
            save(fname, 'Res', 'SE_targets', ...
                'gridSize','nbUEs','N','transmitPowerMax', ...
                'PM','Wmax', ...
                'RULocations','RUmapping','ueLocations');
        else
            fprintf('SE=%.2f not satisfied for this setup.\n', SE_req);
        end
        % -----------------------------------------------------------------

    end % SE loop

end % setups

end
