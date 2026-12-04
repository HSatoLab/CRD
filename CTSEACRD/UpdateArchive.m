function UpdatedArchive = UpdateArchive(Archive,Population,N,Algorithm)
% Update the C-TSEA stage-1 archive. Feasible storage is unchanged; when
% the archive is short, infeasible candidates are ordered by the ranker
% selected from the algorithm class-name suffix.

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    Feasible = all(Population.cons<=0,2);
    Archive = [Archive,Population(Feasible)];

    if length(Archive)==N
        UpdatedArchive = Archive;
        return;
    end

    if length(Archive)<N
        Candidates = setdiff(Population,Archive);
        if ~isempty(Candidates)
            Candidates = Candidates(any(Candidates.cons>0,2));
        end
        remainSize = N-length(Archive);
        if length(Candidates)<remainSize
            error('UpdateArchive:InsufficientCandidates', ...
                'The stage-1 archive cannot be completed to N solutions.');
        end

        RankPopulation = [Archive,Candidates];
        ConstraintRank = InfeasibleRanking( ...
            RankPopulation,Candidates,remainSize,Algorithm);
        [~,Order] = sort(ConstraintRank,'ascend');
        UpdatedArchive = [Archive,Candidates(Order(1:remainSize))];
        return;
    end

    [UpdatedArchive,~] = ...
        EnvironmentalSelection2(Archive,N,true,Algorithm);
end
