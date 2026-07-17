function [A_base, b_base, intcon, lb, ub_base] = buildBaseMILP( ...
    L, K, nbServingAP_min, nbServingAP_max, RUmapping, Wmax, debugFullCluster)
% BUILDBASEMILP  Build the base MILP constraints for the SINR-aware association.
%
%   [A_base, b_base, intcon, lb, ub_base] = BUILDBASEMILP(L, K, nbServingAP_min,
%   nbServingAP_max, RUmapping, Wmax, debugFullCluster) returns the
%   inequality constraint matrix A_base * v <= b_base, integer variable
%   indices, and lower/upper bounds for the decision variable
%       v = [ x(:); z(:) ],  x in {0,1}^(L*K),  z in {0,1}^L
%   used to model the per-UE association mask and per-AP activation.
%
%   Constraints encoded:
%     - For each UE k:  nbServingAP_min <= sum_l x(l,k) <= nbServingAP_max
%     - For each (l,k): x(l,k) <= z(l)
%     - If debugFullCluster is false, fronthaul cap per DU d:
%       sum_{l in d} z(l) <= Wmax
%
%   Inputs:
%     L                 - number of RUs (APs)
%     K                 - number of UEs
%     nbServingAP_min   - minimum APs serving each UE
%     nbServingAP_max   - maximum APs serving each UE
%     RUmapping         - L x 1 vector mapping each RU to its DU index
%     Wmax              - maximum number of active APs per DU
%     debugFullCluster  - true to skip the fronthaul (Wmax) constraint
%
%   Outputs:
%     A_base, b_base    - inequality system A * v <= b
%     intcon            - indices of integer variables (1..L*K + L)
%     lb, ub_base       - lower/upper bounds for the variable vector

nx    = L*K;
nz    = L;
nvars = nx + nz;

A_base = [];
b_base = [];

% (1) nbServingAP_min per UE: sum_l x(l,k) >= nbServingAP_min
for k = 1:K
    row = zeros(1,nvars);
    idxs = (k-1)*L + (1:L);
    row(idxs) = -1; % -sum_l x(l,k) <= -nbServingAP_min
    A_base = [A_base; row];
    b_base = [b_base; -nbServingAP_min];
end

% (2) nbServingAP_max per UE: sum_l x(l,k) <= nbServingAP_max
for k = 1:K
    row = zeros(1,nvars);
    idxs = (k-1)*L + (1:L);
    row(idxs) = 1;
    A_base = [A_base; row];
    b_base = [b_base; nbServingAP_max];
end

% (3) Link constraint x(l,k) <= z(l)
for l = 1:L
    for k = 1:K
        row = zeros(1,nvars);
        xi = (k-1)*L + l;
        zi = nx + l;
        row(xi) =  1;
        row(zi) = -1;
        A_base = [A_base; row];
        b_base = [b_base; 0];
    end
end

% (4) Fronthaul: for each DU d, sum_{l in d} z(l) <= Wmax
%     (only when NOT in debugFullCluster mode)
if ~debugFullCluster
    allDUs = unique(RUmapping);
    for d = reshape(allDUs,1,[])
        row = zeros(1,nvars);
        RUidx = find(RUmapping == d); % RUs belonging to DU d
        zidx  = nx + RUidx;
        row(zidx) = 1;
        A_base = [A_base; row];
        b_base = [b_base; Wmax];
    end
end

% Bounds and integers
lb      = zeros(nvars,1);
ub_base = ones(nvars,1);
intcon  = 1:nvars;

end
