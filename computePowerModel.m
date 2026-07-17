function PW = computePowerModel(numAP_on, numLinks, K, P)
% COMPUTEPOWERMODEL  End-to-end power (W) for a given activation/association.
%
%   PW = COMPUTEPOWERMODEL(numAP_on, numLinks, K, P) evaluates the
%   node-attributed end-to-end power model (uplink, split 7.2) for a
%   solution with `numAP_on` active O-RUs and `numLinks` enabled
%   (O-RU, UE) links, given the constants struct P from paperParams.
%
%   Attribution:
%     - O-RU: static radio site + ONU + low-PHY processing (filter + FFT);
%     - Cloud: per-O-RU overheads, per-link channel estimation/combining,
%       and per-UE high-PHY baseline, served by nGPP pooled GPPs with
%       nGPP = ceil(cloud GOPS / CmaxGPP) (capacity respected by design);
%     - Always-on: infrastructure/dispatcher (Pfixed) and aggregate OLT.
%
%   Output struct PW (all power fields in W):
%     .GOPS_RU      total GOPS executed at the O-RUs
%     .GOPS_cloud   total GOPS executed at the cloud GPP pool
%     .nGPP         number of active GPPs
%     .P_radio      radio-site power (static + O-RU baseband processing)
%     .P_transport  optical-access power (ONUs + OLT)
%     .P_cloud      cloud processing power (GPP idle + load, incl. cooling)
%     .P_fixed      always-on infrastructure power
%     .P_tot        total end-to-end power

PW.GOPS_RU    = numAP_on * P.SLP;
PW.GOPS_cloud = numAP_on * P.CotherORU + numLinks * P.Ccomb + K * P.FLP;
PW.nGPP       = max(1, ceil(PW.GOPS_cloud / P.CmaxGPP));

PW.P_radio     = numAP_on * (P.PRU0 + P.PRUproc0 + P.DeltaRU * P.SLP / P.CmaxRU);
PW.P_transport = numAP_on * P.PONU + P.POLT;
PW.P_cloud     = (P.PGPP0 * PW.nGPP + P.DeltaGPP * PW.GOPS_cloud / P.CmaxGPP) / P.sigmaCool;
PW.P_fixed     = P.Pfixed;

PW.P_tot = PW.P_fixed + PW.P_radio + PW.P_transport + PW.P_cloud;

end
