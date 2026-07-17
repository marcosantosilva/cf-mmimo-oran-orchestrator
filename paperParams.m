function P = paperParams(N, nbUEs)
% PAPERPARAMS  Central definition of the OFDM, GOPS and power-model constants.
%
%   P = PAPERPARAMS(N, nbUEs) returns a struct with every constant of the
%   end-to-end power model and of the GOPS accounting used in the paper,
%   so that the main simulator (runULCellFreeSINRaware) and the baselines
%   (runBaselines) always share the exact same parametrisation.
%
%   All power values are expressed in WATTS. The consumption coefficients
%   follow Demir et al., "Cell-Free Massive MIMO in O-RAN: Energy-Aware
%   Joint Orchestration of Cloud, Fronthaul, and Radio Resources"
%   (arXiv:2301.06166, Table I) and the references therein (EARTH pico-BS
%   model for the radio site, Intel Xeon-based GPP model for processing).
%
%   Node attribution under the uplink functional split 7.2:
%     - low-PHY (baseband filtering + FFT) executes AT THE O-RU and is
%       charged to the O-RU processing unit (PRUproc0, DeltaRU, CmaxRU);
%     - high-PHY (channel estimation, per-O-RU LP-MMSE combining, LSFD)
%       executes AT THE CLOUD GPP POOL and is charged to the GPPs
%       (PGPP0, DeltaGPP, CmaxGPP), with the number of active GPPs
%       dimensioned as ceil(cloud GOPS / CmaxGPP).
%
%   Inputs:
%     N     - antennas per O-RU
%     nbUEs - number of UEs K (defines tau_p = K)
%
%   Output:
%     P - struct of constants (see field comments below)

%% ------------------------- Sampling / OFDM ------------------------------
P.fs      = 30.72e6;    % sampling frequency (Hz)
P.Ts      = 71.4e-6;    % OFDM symbol duration (s)
P.NDFT    = 2048;       % FFT size
P.Nused   = 1200;       % used subcarriers
P.Nbits   = 12;         % quantisation bits per real dimension
P.B       = 100e6;      % system bandwidth (Hz)
P.fc      = 3.5e9;      % carrier frequency (Hz)

%% ------------------------- Coherence window -----------------------------
P.Nsmooth = 12;                     % subcarriers per coherence block
P.Nslot   = 16;                     % OFDM symbols per coherence block
P.tau_c   = P.Nsmooth * P.Nslot;    % coherence block length (samples)
P.tau_p   = nbUEs;                  % pilot length (orthogonal pilots)
P.preLog  = (P.tau_c - P.tau_p) / P.tau_c;   % pilot-overhead pre-log factor

%% ------------------------- Fronthaul (split 7.2) ------------------------
% Each active O-RU streams frequency-domain per-antenna samples:
%   Rfronthaul = 2*Nbits*Nused*N/Ts  (~12.9 Gbps for N = 32).
% With Rmax = 100 Gbps per O-DU, Wmax = floor(Rmax/Rfronthaul) = 7.
% Wmax is nevertheless received as a simulation input to allow sweeps.
P.Rmax       = 100e9;                          % per-O-DU fronthaul capacity (bps)
P.Rfronthaul = 2 * P.Nbits * P.Nused * N / P.Ts;
P.WmaxNominal = max(1, floor(P.Rmax / P.Rfronthaul));

%% ------------------------- Power model (WATTS) --------------------------
P.PRU0      = 6.8 * N;  % W  static radio-site power per active O-RU (EARTH pico, per antenna chain)
P.PONU      = 7.7;      % W  ONU power per active O-RU
P.POLT      = 20;       % W  aggregate OLT power (always on; LC-level detail abstracted)
P.Pfixed    = 120;      % W  infrastructure/dispatcher power (always on)
P.PGPP0     = 20.8;     % W  idle power per active cloud GPP
P.PRUproc0  = 20.8;     % W  idle power of the O-RU baseband processing unit
P.DeltaGPP  = 74;       % W  load-dependent GPP power slope
P.DeltaRU   = 74;       % W  load-dependent O-RU processing power slope
P.CmaxGPP   = 180;      % GOPS  per-GPP processing capacity
P.CmaxRU    = 180;      % GOPS  per-O-RU processing capacity
P.sigmaCool = 0.9;      %       cloud cooling efficiency

%% ------------------------- GOPS accounting ------------------------------
% O-RU side (low-PHY): baseband filtering + FFT, per active O-RU.
P.Cfilter = 40 * N * P.fs / 1e9;
P.CDFT    = (8 * N * P.NDFT * log2(P.NDFT) / P.Ts) / 1e9;
P.SLP     = P.Cfilter + P.CDFT;     % O-RU low-PHY GOPS (must fit CmaxRU)
assert(P.SLP <= P.CmaxRU, ...
    'paperParams: low-PHY load (%.1f GOPS) exceeds per-O-RU capacity (%d GOPS).', ...
    P.SLP, P.CmaxRU);

% Cloud side, per active O-RU: remaining O-RU-dependent operations
% (OFDM-chain overheads not captured by filter/FFT).
P.CotherORU = ((P.Nbits/16)^1.2) * (1.3 * N) + ((P.Nbits/16)^0.2) * (2.7 * sqrt(N));

% Cloud side, per (O-RU, UE) link: channel estimation + LP-MMSE combining
% computation for one O-RU-UE association.
P.Ccomb = P.Nused / (P.Ts * P.tau_c * 1e9) * ...
    ((8*N*P.tau_p + 8*N^2) * P.tau_p + (4*N^2 + 4*N) * P.tau_p + 8*(N^3 - N)/3);

% Cloud side, per UE: baseline high-PHY per-UE load (demodulation/decoding
% chain), independent of the clustering decision.
P.FLP = ((P.Nbits/16)^1.2) * 1.3 + 8;

%% ------------------------- ILP objective coefficients -------------------
% Linear surrogate costs for Stage 1 (in W). The step-wise GPP idle power
% (ceil) is amortised per GOPS, mirroring the surrogate used in
% arXiv:2301.06166 (their PPz2 / PPrho2 construction).
P.costPerActiveRU = P.PRU0 + P.PONU + P.PRUproc0 + P.DeltaRU * P.SLP / P.CmaxRU ...
    + (P.DeltaGPP + P.PGPP0) / (P.sigmaCool * P.CmaxGPP) * P.CotherORU;
P.costPerLink     = (P.DeltaGPP + P.PGPP0) / (P.sigmaCool * P.CmaxGPP) * P.Ccomb;

end
