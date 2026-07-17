function [mm, FF, NN] = spectralCoefficients( ...
    H, Hest, C, noiseVar, nbUEs, nbAPs, nbRealizations, N, pNominal, servingAPs)
% SPECTRALCOEFFICIENTS  Statistical SE coefficients used by the SINR-aware MILP.
%
%   [mm, FF, NN] = SPECTRALCOEFFICIENTS(H, Hest, C, noiseVar, nbUEs, nbAPs,
%   nbRealizations, N, pNominal, servingAPs) computes the per-UE uplink
%   statistics needed to set up the linear SINR system used by the power
%   allocation step of runULCellFreeSINRaware:
%       m_kj = E[ |LSFD_k^H * g_kj|^2 ]   (interference / signal terms)
%       n_k  = | E[ LSFD_k^H * g_kk ] |^2 (squared mean useful gain)
%       F_k  = LSFD_k^H * F * LSFD_k     (combined noise term)
%
%   The local combiner is the LP-MMSE receiver of eq. (12) of the paper,
%       v_{l,k} = ( pNominal * sum_{i in D_l} ( h_hat_{l,i} h_hat_{l,i}^H
%                   + C_{l,i} ) + noiseVar * I )^{-1} h_hat_{l,k},
%   built with the error covariance C and a nominal per-UE power pNominal
%   (equal-power design, as in the virtual UL-DL duality of [20]); the
%   omitted rho_k scale factor cancels in every SINR ratio.
%
%   Inputs:
%     H, Hest        - true channels and MMSE estimates
%     C              - N x N x nbUEs x nbAPs estimation-error covariances
%     noiseVar       - uplink noise variance (linear, consistent units)
%     pNominal       - scalar nominal UL power used to design the combiner
%     servingAPs     - nbAPs x nbUEs binary association mask
%
%   Outputs:
%     mm - nbUEs x nbUEs cross-UE interference matrix
%     FF - nbUEs x 1 noise term per UE
%     NN - nbUEs x 1 squared mean useful gain per UE

effectiveGains        = zeros(nbAPs, nbUEs, nbUEs);
effectiveGainsExp     = zeros(nbAPs, nbUEs, nbUEs);
LSFDParams            = zeros(nbAPs, nbUEs);
effectiveGainsOuterExp= zeros(nbAPs, nbAPs, nbUEs, nbUEs);
F                     = zeros(nbAPs, nbAPs, nbUEs);
eyeN                  = eye(N);

% Sum of estimation-error covariances of the UEs served by each O-RU. This
% is deterministic (independent of the channel realisation), so it is
% precomputed once and reused inside the LP-MMSE combiner.
CerrSum = cell(nbAPs, 1);
for l = 1:nbAPs
    servedIdx = find(servingAPs(l, :) == 1);
    Csum = zeros(N, N);
    for ii = servedIdx
        Csum = Csum + C(:, :, ii, l);
    end
    CerrSum{l} = Csum;
end

for r = 1:nbRealizations
    for l = 1:nbAPs
        Hcurr    = reshape(H(:,l,:,r), [N nbUEs]);
        HHatCurr = reshape(Hest(:,l,servingAPs(l,:) == 1,r), ...
                           [N sum(servingAPs(l,:))]);

        % LP-MMSE inverse for O-RU l, eq. (12): power-weighted sum of the
        % served UEs' estimate outer products plus error covariances.
        Cmat = pNominal*(HHatCurr*HHatCurr' + CerrSum{l}) + noiseVar*eyeN;

        currentUE = 1;
        for k = 1:nbUEs
            if servingAPs(l, k) ~= 0
                vkLMMSE = Cmat\HHatCurr(:, currentUE);
                F(l,l,k) = F(l,l,k) + (vkLMMSE' * vkLMMSE);
                currentUE = currentUE + 1;
            else
                vkLMMSE = zeros(N,1);
            end
            for kInf = 1:nbUEs
                effectiveGains(l, k, kInf) = vkLMMSE'*Hcurr(:,kInf);
            end
        end
    end

    effectiveGainsExp = effectiveGainsExp + effectiveGains;
    for k = 1:nbUEs
        for kInf = 1:nbUEs
            effectiveGainsOuterExp(:, :,k,kInf) = ...
                effectiveGainsOuterExp(:, :,k,kInf) + ...
                effectiveGains(:,k,kInf)*effectiveGains(:,k,kInf)';
        end
    end
end

effectiveGainsOuterExp = effectiveGainsOuterExp/nbRealizations;
effectiveGainsExp      = effectiveGainsExp/nbRealizations;
F                      = noiseVar*F/nbRealizations;

for k = 1:nbUEs
    LSFDParams(:,k) = pNominal * ...
        pinv(sum(effectiveGainsOuterExp(:,:,k,:), 4) + F(:, :, k)) * ...
        effectiveGainsExp(:, k, k);
end

MatrixTeste = zeros(nbUEs, nbUEs);
FF          = zeros(nbUEs, 1);
NN = zeros(nbUEs,1);
for k = 1:nbUEs
    % n_kk = | E{ g_kk } |^2
    NN(k) = abs( LSFDParams(:,k)' * effectiveGainsExp(:,k,k) )^2;
end

for k = 1:nbUEs
    for j = 1:nbUEs
        MatrixTeste(k,j) = real(LSFDParams(:,k)' * ...
            effectiveGainsOuterExp(:,:,k,j) * LSFDParams(:,k));
    end
    FF(k) = real(LSFDParams(:,k)' * F(:,:,k) * LSFDParams(:,k));
end

mm   = MatrixTeste;


end
