classdef CTSEACRD < ALGORITHM
% <2026> <multi/many> <real/integer/label/binary/permutation> <constrained>
% C-TSEA with CRD-based infeasible-solution ranking
%
% To use another ranking method, copy this folder and replace the CRD
% suffix in the folder name, algorithm file name, and classdef name
% with CVSum, CVMax, RankSum, or RankMax.
% Stage-1 AR-MOEA population evolution remains unconstrained and unchanged.
% The selected ranker is used when the stage-1 archive is filled with
% infeasible candidates and in the constrained SPEA2 stage 2.

%------------------------------- Reference --------------------------------
% F. Ming, W. Gong, H. Zhen, S. Li, L. Wang, and Z. Liao. A simple
% two-stage evolutionary algorithm for constrained multi-objective
% optimization. Knowledge-Based Systems, 2021, 228: 107263.
%--------------------------------------------------------------------------

    methods
        function main(Algorithm,Problem)
            Population = Problem.Initialization();
            W = UniformPoint(Problem.N,Problem.M);
            [ARMOEA_Archive,RefPoint,Range] = ...
                UpdateRefPoint(Population.objs,W,[]);
            Feasible = all(Population.cons<=0,2);
            Archive = Population(Feasible);
            stage_conver = 0;

            while Algorithm.NotTerminated(Population)
                if Problem.FE<0.5*Problem.maxFE
                    MatingPool = MatingSelection1( ...
                        Population,RefPoint,Range);
                    Offspring = OperatorGA(Problem,Population(MatingPool));
                    [ARMOEA_Archive,RefPoint,Range] = UpdateRefPoint( ...
                        [ARMOEA_Archive;Offspring.objs],W,Range);
                    Archive = UpdateArchive( ...
                        Archive,[Population,Offspring], ...
                        Problem.N,Algorithm);
                    [Population,Range] = EnvironmentalSelection1( ...
                        [Population,Offspring],RefPoint,Range,Problem.N);
                else
                    if stage_conver==0
                        temp = Population;
                        Population = Archive;
                        Archive = temp; %#ok<NASGU>
                        stage_conver = 1;
                    end

                    % Recompute stage-2 mating fitness on the current
                    % population, as in the CHT-integrated baseline.
                    [~,Stage2Fitness] = EnvironmentalSelection2( ...
                        Population,length(Population),false,Algorithm);
                    MatingIndex = TournamentSelection( ...
                        2,Problem.N,Stage2Fitness);
                    Offspring = OperatorGA(Problem,Population(MatingIndex));
                    [Population,~] = EnvironmentalSelection2( ...
                        [Population,Offspring],Problem.N,true,Algorithm);
                end
            end
        end
    end
end
