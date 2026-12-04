function InfeasibleRank = ...
    InfeasibleRanking(Population,Infeasible,nNeeded,Algorithm)
% Select and execute the infeasible-solution ranker from the algorithm
% class-name suffix. Supported suffixes are CVSum, CVMax, RankSum, RankMax,
% and CRD.

    AlgorithmName = class(Algorithm);
    if endsWith(AlgorithmName,'CVSum')
        InfeasibleRank = CVSum_Rank(Population,Infeasible,nNeeded);
    elseif endsWith(AlgorithmName,'CVMax')
        InfeasibleRank = CVMax_Rank(Population,Infeasible,nNeeded);
    elseif endsWith(AlgorithmName,'RankSum')
        InfeasibleRank = RankSum_Rank(Population,Infeasible,nNeeded);
    elseif endsWith(AlgorithmName,'RankMax')
        InfeasibleRank = RankMax_Rank(Population,Infeasible,nNeeded);
    % elseif endsWith(AlgorithmName,'CRS')
    %     InfeasibleRank = CRS_Rank( ...
    %         Population,Infeasible,0.25,0.25,1.00);
    elseif endsWith(AlgorithmName,'CRD')
        InfeasibleRank = CRD_Rank(Population,Infeasible,nNeeded);
    else
        error('InfeasibleRanking:UnknownMethod', ...
            'Unknown infeasible ranking method for algorithm: %s', ...
            AlgorithmName);
    end

    InfeasibleRank = InfeasibleRank(:);
    nInfeasible = length(Infeasible);
    if numel(InfeasibleRank)~=nInfeasible || ...
            ~isequal(sort(InfeasibleRank),(1:nInfeasible)')
        error('InfeasibleRanking:InvalidRank', ...
            'The ranker must return a permutation of 1:nF.');
    end
end
