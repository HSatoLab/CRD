function [Population,Fitness] = Main_task_EnvironmentalSelection( ...
    Population,N,isOrigin,sortOutput,Algorithm)
% Environmental selection for MTCMO's main task.
%
% If isOrigin is true, feasible candidates retain the original objective-
% space SPEA2 mechanism and globally infeasible candidates are ordered by
% the ranker selected from the algorithm class-name suffix. The relaxed
% auxiliary task remains in its original separate function.

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    if nargin<4 || isempty(sortOutput)
        sortOutput = true;
    end
    N = min(N,length(Population));

    if ~isOrigin || isempty(Population.cons)
        [Population,Fitness] = OriginalCDPSelection( ...
            Population,N,isOrigin);
        [Population,Fitness] = MaybeSort(Population,Fitness,sortOutput);
        return;
    end

    Feasible = all(Population.cons<=0,2);
    nFeasible = nnz(Feasible);

    if nFeasible>=N
        [Population,Fitness] = OriginalCDPSelection(Population,N,true);
        [Population,Fitness] = MaybeSort(Population,Fitness,sortOutput);
        return;
    end

    InfeasibleIndex = find(~Feasible);
    nNeeded = N-nFeasible;
    ConstraintRank = InfeasibleRanking( ...
        Population,Population(InfeasibleIndex),nNeeded,Algorithm);

    SelectedLocal = ConstraintRank<=nNeeded;
    SelectedInfeasible = InfeasibleIndex(SelectedLocal);
    Next = Feasible';
    Next(SelectedInfeasible) = true;

    FitnessAll = inf(1,length(Population));
    if nFeasible>0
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
    [Population,Fitness] = MaybeSort(Population,Fitness,sortOutput);
end

function [Population,Fitness] = MaybeSort(Population,Fitness,sortOutput)
% MTCMO sorts the main population after environmental selection, but not at
% initialization. Keeping this distinction avoids an unnecessary initial
% reordering while preserving the base algorithm thereafter.

    if sortOutput
        [Fitness,Order] = sort(Fitness,'ascend');
        Population = Population(Order);
    end
end

function [Population,Fitness] = OriginalCDPSelection(Population,N,isOrigin)
    if isOrigin && ~isempty(Population.cons)
        Fitness = CalFitness(Population.objs,Population.cons);
    else
        Fitness = CalFitness(Population.objs);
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
