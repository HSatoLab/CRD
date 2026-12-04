function [Population,Fitness] = ...
    EnvironmentalSelection_CDP(Population,N,Algorithm)
% Environmental selection for APSEA's constrained SPEA2 population.
%
% The original objective-space SPEA2 mechanism is retained for feasible
% candidates. If fewer than N feasible candidates exist, all feasible
% candidates survive and the remaining slots are filled by the ranker
% selected from the algorithm class-name suffix. The returned Fitness is
% also used by APSEA's binary tournament mating selection.

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    N = min(N,length(Population));

    %% Unconstrained problem: original APSEA selection
    if isempty(Population.cons)
        [Population,Fitness] = OriginalCDPSelection(Population,N);
        return;
    end

    Feasible = all(Population.cons<=0,2);
    nFeasible = nnz(Feasible);

    %% Enough feasible candidates: exact original APSEA selection
    if nFeasible >= N
        [Population,Fitness] = OriginalCDPSelection(Population,N);
        return;
    end

    %% Keep all feasible candidates and fill the remainder by the selected CHT
    InfeasibleIndex = find(~Feasible);
    nNeeded = N-nFeasible;
    ConstraintRank = InfeasibleRanking( ...
        Population,Population(InfeasibleIndex),nNeeded,Algorithm);

    SelectedLocal = ConstraintRank<=nNeeded;
    SelectedInfeasible = InfeasibleIndex(SelectedLocal);
    Next = Feasible';
    Next(SelectedInfeasible) = true;

    %% Preserve the base APSEA fitness of feasible candidates exactly
    FitnessAll = inf(1,length(Population));
    if nFeasible > 0
        BaseFitness = CalFitness(Population.objs,Population.cons);
        FitnessAll(Feasible) = BaseFitness(Feasible);
        Offset = max(BaseFitness(Feasible));
    else
        Offset = 0;
    end
    FitnessAll(SelectedInfeasible) = ...
        Offset + ConstraintRank(SelectedLocal)';

    Population = Population(Next);
    Fitness = FitnessAll(Next);
end

function [Population,Fitness] = OriginalCDPSelection(Population,N)
% Original APSEA CDP-based SPEA2 environmental selection.

    if isempty(Population.cons)
        Fitness = CalFitness(Population.objs);
    else
        Fitness = CalFitness(Population.objs,Population.cons);
    end
    Next = Fitness<1;
    if sum(Next)<N
        [~,Order] = sort(Fitness,'ascend');
        Next(Order(1:N)) = true;
    elseif sum(Next)>N
        Del = Truncation(Population(Next).objs,sum(Next)-N);
        Temp = find(Next);
        Next(Temp(Del)) = false;
    end
    Population = Population(Next);
    Fitness = Fitness(Next);
end

function Del = Truncation(PopObj,K)
% Original SPEA2 distance truncation.

    Distance = pdist2(PopObj,PopObj);
    Distance(logical(eye(length(Distance)))) = inf;
    Del = false(1,size(PopObj,1));
    while sum(Del)<K
        Remain = find(~Del);
        Temp = sort(Distance(Remain,Remain),2);
        [~,Order] = sortrows(Temp);
        Del(Remain(Order(1))) = true;
    end
end
