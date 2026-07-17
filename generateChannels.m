function [H, Hhat_MMSE, C, nmse_MMSE] = generateChannels(R, noiseVar, nbRealizations, nbUEs, nbAPs, N, transmitPower, tauP)
% GENERATECHANNELS  Generate NLoS channels and their MMSE pilot estimates.
%
%   [H, Hhat_MMSE, C, nmse_MMSE] = GENERATECHANNELS(R, noiseVar,
%   nbRealizations, nbUEs, nbAPs, N, transmitPower, tauP) draws Rayleigh
%   channel realisations from the per-(UE,AP) spatial correlation tensor R
%   and computes the corresponding MMSE channel estimates from a tau_p-long
%   uplink pilot transmission.
%
%   Inputs:
%     R              - N x N x nbUEs x nbAPs spatial correlation tensor
%     noiseVar       - thermal noise variance (linear)
%     nbRealizations - number of Monte Carlo channel realisations
%     nbUEs          - number of UEs (K)
%     nbAPs          - number of APs (L)
%     N              - number of antennas per AP
%     transmitPower  - per-UE pilot transmit power (linear)
%     tauP           - pilot length (samples)
%
%   Outputs:
%     H         - N x nbAPs x nbUEs x nbRealizations true channels
%     Hhat_MMSE - N x nbAPs x nbUEs x nbRealizations MMSE estimates
%     C         - N x N x nbUEs x nbAPs error covariance per (UE, AP)
%     nmse_MMSE - nbAPs x nbUEs x nbRealizations per-realisation NMSE

    % Pre-allocate. The circularly-symmetric complex Gaussian draws carry a
    % 1/sqrt(2) factor per real dimension so that E{|.|^2} matches the
    % nominal variance (channel with correlation R, pilot noise with
    % variance noiseVar); without it the effective SNR is inflated by ~3 dB.
    Np = sqrt(0.5*noiseVar)*(randn(N,nbAPs, nbUEs, nbRealizations) + 1i*randn(N,nbAPs,nbUEs, nbRealizations));
    eyeN = eye(N);
    H = zeros(N, nbAPs, nbUEs, nbRealizations);
    C = zeros(N, N, nbUEs, nbAPs);
    Hhat_MMSE = zeros(N, nbAPs, nbUEs, nbRealizations);
    nmse_MMSE = zeros(nbAPs, nbUEs, nbRealizations);
    for l = 1:nbAPs
        for k = 1:nbUEs
            scaledRsqrt = sqrtm(R(:,:,k,l));
            % Estimate inside the same loop to save iterations
            psiInv = (transmitPower*tauP*R(:,:,k,l) + noiseVar*eyeN);

            for r = 1:nbRealizations
                hNLoS = scaledRsqrt*sqrt(0.5)*(randn(N,1) + 1i*randn(N,1));
                H(:, l, k, r) = H(:, l, k, r) + hNLoS;
                yp = sqrt(transmitPower)*tauP*H(:,l,k,r) + sqrt(tauP)*Np(:,l,k,r);
                RPsi = R(:,:,k,l) / psiInv;
                Hhat_MMSE(:,l,k,r) =  sqrt(transmitPower)*RPsi*yp;
                nmse_MMSE(l,k,r) = norm(Hhat_MMSE(:,l,k,r) - H(:,l,k,r))/norm(H(:,l,k,r));
            end
            C(:, :, k, l) = R(:,:,k,l) - transmitPower*tauP*(R(:,:,k,l) / psiInv)*R(:,:,k,l);
        end
    end
end