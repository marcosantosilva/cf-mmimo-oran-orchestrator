function G = greedyAssociation(betaNLoS, idxSort, RUmapping, Wmax, ...
    H, Hest, C, noiseVar, K, L, nbRealizations, N, transmitPowerMax, ...
    gamma, preLog, nbServingAP_min, nbServingAP_max)
% GREEDYASSOCIATION  Fronthaul-aware greedy top-M association + power check.
%
%   G = GREEDYASSOCIATION(...) grows a user-centric association by assigning
%   each UE its M strongest O-RUs (largest large-scale gain), respecting the
%   per-O-DU activation cap Wmax greedily (an O-RU in a saturated O-DU is
%   skipped for the next strongest candidate), and increases M until the
%   Stage-2 uplink power-feasibility check succeeds. It is used both as the
%   'greedy' baseline (runBaselines) and as the feasibility anchor / warm
%   start of the proposed scheme (runULCellFreeSINRaware), so that both use
%   exactly the same construction.
%
%   Inputs mirror the Stage-2 statistics pipeline; `idxSort` is the per-UE
%   descending ordering of betaNLoS (L x K).
%
%   Output struct G:
%     .feasible   true if a feasible M was found
%     .M          the smallest feasible cluster size
%     .servingAPs L x K binary association
%     .zz_bin     L x 1 active-O-RU indicator
%     .rho        K x 1 feasible UL power vector (if feasible)
%     .SE_UL      K x 1 achievable UL SE with pre-log (if feasible)
%     .tMc        accumulated Monte-Carlo time spent in Stage-2 checks

G = struct('feasible', false, 'M', NaN, ...
    'servingAPs', zeros(L,K), 'zz_bin', zeros(L,1), ...
    'rho', [], 'SE_UL', [], 'tMc', 0);

for Mtry = nbServingAP_min:nbServingAP_max
    % --- Greedy top-M association under the per-DU cap -------------------
    servingAPs  = zeros(L, K);
    activePerDU = zeros(max(RUmapping), 1);
    zz_bin      = zeros(L, 1);

    for r = 1:Mtry
        for k = 1:K
            for c = 1:L
                l = idxSort(c, k);
                if servingAPs(l, k) == 1
                    continue;   % already serving this UE
                end
                d = RUmapping(l);
                if zz_bin(l) == 1 || activePerDU(d) < Wmax
                    if zz_bin(l) == 0
                        zz_bin(l)      = 1;
                        activePerDU(d) = activePerDU(d) + 1;
                    end
                    servingAPs(l, k) = 1;
                    break;
                end
            end
        end
    end

    if any(sum(servingAPs, 1) < nbServingAP_min)
        break;   % some UE could not get a serving O-RU: no larger M helps
    end

    % --- Stage 2: LSFD power feasibility --------------------------------
    tStats = tic;
    [mm, FF, NN] = spectralCoefficients( ...
        H, Hest, C, noiseVar, K, L, nbRealizations, N, ...
        transmitPowerMax, servingAPs);
    G.tMc = G.tMc + toc(tStats);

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

    % --- Feasible -------------------------------------------------------
    tStats = tic;
    SE_UL = preLog * spectralEfficiencies( ...
        H, Hest, C, noiseVar, K, L, nbRealizations, N, rho, ...
        transmitPowerMax, servingAPs);
    G.tMc = G.tMc + toc(tStats);

    G.feasible   = true;
    G.M          = Mtry;
    G.servingAPs = servingAPs;
    G.zz_bin     = zz_bin;
    G.rho        = rho;
    G.SE_UL      = SE_UL;
    return;
end

end
