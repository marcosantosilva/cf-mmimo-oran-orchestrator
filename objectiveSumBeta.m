function c = objectiveSumBeta(beta)
% OBJECTIVESUMBETA  Linear cost vector for a sum-of-beta MILP objective.
%
%   c = OBJECTIVESUMBETA(beta) flattens `beta` into a column vector and
%   negates it so a minimising solver maximises sum(x .* beta).
%
%   Inputs:
%     beta - matrix of large-scale fading coefficients (any shape;
%            commonly L x K where L = APs and K = UEs)
%
%   Outputs:
%     c    - numel(beta) x 1 column vector with c = -beta(:)
    c = -reshape(beta, [], 1);
end
