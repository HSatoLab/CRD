function C2 = CVMax_Rank(Population,Infeasible,nSelect) %#ok<INUSD>
%CVMax_Rank - Strict ranking by the maximum raw constraint violation.
%
%   C2 = CVMax_Rank(Population,Infeasible,nSelect)
%
% For each infeasible solution x, the scalar score is
%
%       CVmax(x) = max_j max(0,g_j(x)).
%
% Smaller scores are preferred. Feasibility itself is handled outside this
% function by the caller. Population and nSelect are accepted
% only to keep the same interface as CRD_Rank. Exact score ties are resolved
% by random order and do not use objective-function information.

    nF = length(Infeasible);
    C2 = zeros(nF,1);
    if nF == 0
        return;
    end

    Violation = max(0,Infeasible.cons);
    if isempty(Violation)
        Score = zeros(nF,1);
    else
        Score = max(Violation,[],2);
    end

    Shuffle = randperm(nF)';
    [~,Order] = sort(Score(Shuffle),'ascend');
    C2(Shuffle(Order)) = (1:nF)';
end
