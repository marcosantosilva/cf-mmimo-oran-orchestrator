function [SEsUL, MatrixTeste, FF] = spectralEfficiencies(H, Hest, C, noiseVar, nbUEs, nbAPs, nbRealizations, N, transmitPower, pNominal, servingAPs)
% SPECTRALEFFICIENCIES  Per-UE uplink spectral efficiency under LSFD.
%
%   [SEsUL, MatrixTeste, FF] = SPECTRALEFFICIENCIES(H, Hest, C, noiseVar,
%   nbUEs, nbAPs, nbRealizations, N, transmitPower, pNominal, servingAPs)
%   evaluates the achievable uplink SE for each UE k under LP-MMSE local
%   combining plus Large-Scale Fading Decoding (LSFD), given a (UE, AP)
%   association mask `servingAPs` and the per-UE allocated powers
%   `transmitPower`.
%
%   The local combiner is the LP-MMSE receiver of eq. (12) of the paper,
%   built with the error covariance C and a nominal per-UE power pNominal
%   (identical to the combiner used in SPECTRALCOEFFICIENTS, so that this
%   SE evaluation is consistent with the power-feasibility design); the
%   allocated powers `transmitPower` enter only the SINR numerator and
%   interference/noise denominator.
%
%   Inputs:
%     H              - N x nbAPs x nbUEs x nbRealizations true channels
%     Hest           - N x nbAPs x nbUEs x nbRealizations MMSE estimates
%     C              - N x N x nbUEs x nbAPs estimation-error covariances
%     noiseVar       - thermal noise variance (linear, consistent units)
%     nbUEs, nbAPs   - K and L dimensions
%     nbRealizations - number of Monte Carlo channel realisations
%     N              - antennas per AP
%     transmitPower  - nbUEs x 1 vector of per-UE allocated powers (linear)
%     pNominal       - scalar nominal UL power used to design the combiner
%     servingAPs     - nbAPs x nbUEs binary association mask
%
%   Outputs:
%     SEsUL       - nbUEs x 1 vector of UL SE (b/s/Hz per UE)
%     MatrixTeste - nbUEs x nbUEs interference matrix (m_kj)
%     FF          - nbUEs x 1 noise term per UE

effectiveGains = zeros(nbAPs, nbUEs, nbUEs);
effectiveGainsExp =  zeros(nbAPs, nbUEs, nbUEs);
LSFDParams = zeros(nbAPs, nbUEs);
SINRs = zeros(nbUEs, 1);
effectiveGainsOuterExp = zeros(nbAPs, nbAPs, nbUEs, nbUEs);
F = zeros(nbAPs, nbAPs, nbUEs);
eyeN = eye(N);

% Sum of estimation-error covariances of the UEs served by each O-RU
% (deterministic; precomputed once for the LP-MMSE combiner).
CerrSum = cell(nbAPs, 1);
for l = 1:nbAPs
    servedIdx = find(servingAPs(l, :) == 1);
    Csum = zeros(N, N);
    for ii = servedIdx
        Csum = Csum + C(:, :, ii, l);
    end
    CerrSum{l} = Csum;
end

% Go through all channel realizations
for r = 1:nbRealizations
    for l = 1:nbAPs
        Hcurr = reshape(H(:,l,:,r), [N nbUEs]);
        HHatCurr = reshape(Hest(:,l,servingAPs(l,:) == 1,r), [N sum(servingAPs(l,:))]);

        % LP-MMSE inverse for O-RU l, eq. (12).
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
            effectiveGainsOuterExp(:, :,k,kInf) =  effectiveGainsOuterExp(:, :,k,kInf) + effectiveGains(:,k,kInf)*effectiveGains(:,k,kInf)';
        end
    end
end

effectiveGainsOuterExp = effectiveGainsOuterExp/nbRealizations;
effectiveGainsExp = effectiveGainsExp/nbRealizations;
F = noiseVar*F/nbRealizations;
% Compute LSFD parameters considering per-UE transmit power
for k = 1:nbUEs
    LSFDParams(:,k) = transmitPower(k) * ...
        pinv(sum(effectiveGainsOuterExp(:,:,k,:), 4) + F(:,:,k)) * effectiveGainsExp(:, k, k);
end

% added
MatrixTeste = zeros(nbUEs, nbUEs);
FF = zeros(nbUEs, 1);
for k = 1:nbUEs
    for j = 1:nbUEs
        MatrixTeste(k,j) = real(LSFDParams(:,k)' * ...
            effectiveGainsOuterExp(:,:,k,j) * LSFDParams(:,k));
    end
    FF(k) = real(LSFDParams(:,k)' * F(:,:,k) * LSFDParams(:,k));
end

% Compute SINR per UE with individual transmit powers
for k = 1:nbUEs
    aux = 0;
    for j = 1:nbUEs
        aux = aux + transmitPower(j)*effectiveGainsOuterExp(:, :, k, j);
    end
    SINRs(k) = transmitPower(k) * abs( LSFDParams(:,k)'*effectiveGainsExp(:, k, k) )^2 / ...
        (LSFDParams(:,k)'*(aux - transmitPower(k)*effectiveGainsOuterExp(: ,: ,k ,k) + F(:,:,k))*LSFDParams(:,k));
end

SEsUL = log2(1 + SINRs);
end
