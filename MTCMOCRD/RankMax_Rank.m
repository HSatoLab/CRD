function C2 = RankMax_Rank(Population,Infeasible,nSelect) %#ok<INUSD>
%RankMax_Rank - Strict ranking by the maximum IDEA-style constraint rank.
%
%   C2 = RankMax_Rank(Population,Infeasible,nSelect)
%
% Constraint-wise ranks use the same IDEA-style definition as RankSum_Rank:
% satisfaction rank 0; positive violations receive ascending dense ranks
% 1,2,...; equal violation values receive the same rank. The ranks are
% calculated from the complete environmental-selection Population. For an
% infeasible solution x, the scalar score is
%
%       Rmax(x) = max_j r_j(x).
%
% Smaller scores are preferred. This is the maximum-rank counterpart of the
% IDEA-style rank-sum aggregation, inside the same feasibility-first
% framework. Exact score ties are resolved by random order and do not use
% objective-function information.

    nF = length(Infeasible);
    C2 = zeros(nF,1);
    if nF == 0
        return;
    end

    PopCon = Population.cons;
    RankMat = IDEAConstraintRanks(PopCon);
    InfeasibleMask = ~all(PopCon <= 0,2);
    SelectedRanks = RankMat(InfeasibleMask,:);
    if isempty(SelectedRanks)
        Score = zeros(nF,1);
    else
        Score = max(SelectedRanks,[],2);
    end

    if numel(Score) ~= nF
        error('NSGAIIRankMax:InvalidInfeasibleSubset', ...
            'Infeasible must contain every infeasible solution in Population.');
    end

    Shuffle = randperm(nF)';
    [~,Order] = sort(Score(Shuffle),'ascend');
    C2(Shuffle(Order)) = (1:nF)';
end

%% ------------------------------------------------------------------------
function RankMat = IDEAConstraintRanks(PopCon)
% IDEA-style constraint-wise dense ranks.
%
% A solution satisfying constraint j receives rank 0. Positive violation
% levels receive dense ranks 1,2,... in ascending order. Equal violation
% values receive the same rank. The explicit zero prepended to each column
% guarantees that the smallest positive violation receives rank 1 even when
% no solution currently satisfies that constraint.

    [nSol,nCon] = size(PopCon);
    RankMat = zeros(nSol,nCon);
    if nSol == 0 || nCon == 0
        return;
    end

    Violation = max(0,PopCon);
    for j = 1:nCon
        [~,~,Dense] = unique([0;Violation(:,j)],'sorted');
        RankMat(:,j) = Dense(2:end) - 1;
    end
end
