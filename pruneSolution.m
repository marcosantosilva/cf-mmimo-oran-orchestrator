function P = pruneSolution(servingAPs, zz_bin, betaNLoS, H, Hest, C, ...
    noiseVar, K, L, nbRealizations, N, transmitPowerMax, gamma, ...
    nbServingAP_min, enableLinkPrune)
% PRUNESOLUTION  Energy-descent prune of a feasible (UE, O-RU) association.
%
%   Given a Stage-2-feasible association, this greedily removes network
%   resources while the SINR feasibility check keeps holding, to strip the
%   "uniform-growth slack" that any feasible clustering may carry (e.g. the
%   greedy anchor grows every UE's cluster uniformly, over-serving UEs with
%   good geometry). It is applied to the proposed scheme's selected solution
%   and, for the greedyPrune diagnostic baseline, to the greedy association.
%
%   Two stages, each monotone in energy and feasibility-preserving:
%     Stage 1 (per-O-RU, ~322 W each): deactivate the lowest-utility active
%       O-RU (utility = sum of served large-scale gains) whose removal keeps
%       every UE served and the SINR system feasible.
%     Stage 2 (per-link, ~18 W each; optional): remove the weakest served
%       link of an over-served UE; frees an O-RU when it becomes empty, and
%       can unblock a further Stage-1 removal, so the two stages alternate
%       until neither makes progress.
%
%   All removals are verified by the same Stage-2 LSFD power-feasibility test
%   used by the main scheme, so feasibility is never lost.
%
%   Output struct P:
%     .servingAPs, .zz_bin  pruned association
%     .rho                  feasible UL powers of the pruned association
%                           (empty if nothing was pruned)
%     .numPrunedRUs, .numPrunedLinks
%     .tMc                  Monte-Carlo time spent in re-checks

if nargin < 15 || isempty(enableLinkPrune), enableLinkPrune = true; end

P.servingAPs     = servingAPs;
P.zz_bin         = zz_bin;
P.rho            = [];
P.numPrunedRUs   = 0;
P.numPrunedLinks = 0;
P.tMc            = 0;

failBudget     = 2;   % consecutive MC failures before giving up a pass
linkFailBudget = 3;

madeProgress = true;
while madeProgress
    madeProgress = false;

    % -------------------- Stage 1: per-O-RU prune --------------------
    keepGoing = true;
    while keepGoing
        keepGoing  = false;
        activeRUs  = find(P.zz_bin > 0);
        if isempty(activeRUs), break; end
        util = sum(betaNLoS(activeRUs, :) .* P.servingAPs(activeRUs, :), 2);
        [~, ord] = sort(util, 'ascend');   % weakest contributors first

        consecFail = 0;
        for ii = ord.'
            l = activeRUs(ii);
            trialServing = P.servingAPs;  trialServing(l, :) = 0;
            trialZz      = P.zz_bin;      trialZz(l)         = 0;
            if any(sum(trialServing, 1) < nbServingAP_min)
                continue;   % cheap structural skip (no UE left unserved), no MC
            end
            [feas, rho, tmc] = stage2check(trialServing);
            P.tMc = P.tMc + tmc;
            if feas
                P.servingAPs   = trialServing;
                P.zz_bin       = trialZz;
                P.rho          = rho;
                P.numPrunedRUs = P.numPrunedRUs + 1;
                keepGoing      = true;
                madeProgress   = true;
                break;          % restart with recomputed utilities
            else
                consecFail = consecFail + 1;
                if consecFail >= failBudget, break; end
            end
        end
    end

    % -------------------- Stage 2: per-link prune --------------------
    if enableLinkPrune
        clusterSize = sum(P.servingAPs, 1);           % 1 x K
        [~, ueOrder] = sort(clusterSize, 'descend');  % most over-served first
        consecFail = 0;
        for k = ueOrder
            if sum(P.servingAPs(:, k)) <= nbServingAP_min
                continue;
            end
            served = find(P.servingAPs(:, k) > 0);
            [~, wIdx] = min(betaNLoS(served, k));      % weakest served link
            lw = served(wIdx);

            trialServing = P.servingAPs;  trialServing(lw, k) = 0;
            trialZz      = P.zz_bin;
            if ~any(trialServing(lw, :)),  trialZz(lw) = 0;  end  % freed O-RU

            [feas, rho, tmc] = stage2check(trialServing);
            P.tMc = P.tMc + tmc;
            if feas
                P.servingAPs     = trialServing;
                P.zz_bin         = trialZz;
                P.rho            = rho;
                P.numPrunedLinks = P.numPrunedLinks + 1;
                madeProgress     = true;   % may unblock a Stage-1 removal
                consecFail       = 0;
            else
                consecFail = consecFail + 1;
                if consecFail >= linkFailBudget, break; end
            end
        end
    end
end

    % ---- nested Stage-2 feasibility check (captures H, Hest, C, ...) ----
    function [feas, rho, tmc] = stage2check(serving)
        tS = tic;
        [mm, FF, NN] = spectralCoefficients( ...
            H, Hest, C, noiseVar, K, L, nbRealizations, N, ...
            transmitPowerMax, serving);
        tmc = toc(tS);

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
