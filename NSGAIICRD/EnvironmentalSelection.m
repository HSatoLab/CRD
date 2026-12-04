function [Population,FrontNo,CrowdDis] = EnvironmentalSelection(Population,N,Algorithm)
    N = min(N,length(Population));

    %% Separate feasible and infeasible solutions
    if isempty(Population.cons)
        Feasible = true(length(Population),1);
    else
        Feasible = all(Population.cons <= 0,2);
    end
    nFeasible = nnz(Feasible);

    %% Ordinary NSGA-II is sufficient when at least N feasible solutions exist
    if nFeasible >= N
        [Population,FrontNo,CrowdDis] = ...
            StandardSelection(Population(Feasible),N);
        return;
    end

    %% Select the required infeasible solutions using the chosen ranker
    InfeasibleIndex = find(~Feasible);
    nNeeded = N - nFeasible;

    InfeasibleRank = InfeasibleRanking( ...
        Population,Population(InfeasibleIndex),nNeeded,Algorithm);

    %% Keep every feasible solution and fill the remaining slots by the infeasible rank
    SelectedInfeasibleLocal = InfeasibleRank <= nNeeded;
    SelectedInfeasible = InfeasibleIndex(SelectedInfeasibleLocal);
    Next = Feasible';
    Next(SelectedInfeasible) = true;

    %% Construct the NSGA-II mating metrics for the selected population
    FrontNo  = inf(1,length(Population));
    CrowdDis = zeros(1,length(Population));

    if nFeasible > 0
        FeasiblePopulation = Population(Feasible);
        [FeasibleFrontNo,~] = NDSort(FeasiblePopulation.objs,inf);
        FeasibleCrowdDis = CrowdingDistance( ...
            FeasiblePopulation.objs,FeasibleFrontNo);
        FrontNo(Feasible)  = FeasibleFrontNo;
        CrowdDis(Feasible) = FeasibleCrowdDis;
        LastFeasibleFront  = max(FeasibleFrontNo);
    else
        LastFeasibleFront = 0;
    end

    FrontNo(SelectedInfeasible) = ...
        LastFeasibleFront + InfeasibleRank(SelectedInfeasibleLocal)';

    %% Population for the next generation
    Population = Population(Next);
    FrontNo    = FrontNo(Next);
    CrowdDis   = CrowdDis(Next);
end

function [Population,FrontNo,CrowdDis] = ...
    StandardSelection(Population,N)
% Ordinary unconstrained NSGA-II environmental selection.

    [FrontNo,MaxFNo] = NDSort(Population.objs,N);
    Next = FrontNo < MaxFNo;
    CrowdDis = CrowdingDistance(Population.objs,FrontNo);

    Last = find(FrontNo == MaxFNo);
    [~,Rank] = sort(CrowdDis(Last),'descend');
    Next(Last(Rank(1:N-sum(Next)))) = true;

    Population = Population(Next);
    FrontNo    = FrontNo(Next);
    CrowdDis   = CrowdDis(Next);
end
