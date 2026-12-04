classdef MTCMOCRD < ALGORITHM
% <2026> <multi> <real/integer/label/binary/permutation> <constrained>
% MTCMO with CRD-based infeasible-solution ranking
%
% To use another ranking method, copy this folder and replace the CRD
% suffix in the folder name, algorithm file name, and classdef name
% with CVSum, CVMax, RankSum, or RankMax.
% Only Population1, MTCMO's original constrained main task, uses the
% selected ranker. The dynamic epsilon-relaxed auxiliary task is unchanged.

%------------------------------- Reference --------------------------------
% K. Qiao, K. Yu, B. Qu, J. Liang, H. Song, C. Yue, H. Lin, and K. C. Tan.
% Dynamic auxiliary task-based evolutionary multitasking for constrained
% multi-objective optimization. IEEE Transactions on Evolutionary
% Computation, 2023, 27(3): 642-656.
%--------------------------------------------------------------------------

    methods
        function main(Algorithm,Problem)
            Population1 = Problem.Initialization();
            [Population1,Fitness1] = Main_task_EnvironmentalSelection( ...
                Population1,Problem.N,true,false,Algorithm);

            Population2 = Problem.Initialization();
            Fitness2 = CalFitness(Population2.objs,Population2.cons);

            cons = [Population1.cons;Population2.cons];
            cons(cons<0) = 0;
            VAR0 = max(sum(cons,2));
            if VAR0 == 0
                VAR0 = 1;
            end
            X = 0;

            while Algorithm.NotTerminated(Population1)
                cp = (-log(VAR0)-6)/log(1-0.5);
                VAR = VAR0*(1-X)^cp;

                MatingPool1 = TournamentSelection(2,Problem.N,Fitness1);
                Offspring1 = OperatorGAhalf( ...
                    Problem,Population1(MatingPool1));
                MatingPool2 = TournamentSelection(2,Problem.N,Fitness2);
                Offspring2 = OperatorGAhalf( ...
                    Problem,Population2(MatingPool2));

                [Population1,Fitness1] = Main_task_EnvironmentalSelection( ...
                    [Population1,Offspring1,Offspring2], ...
                    Problem.N,true,true,Algorithm);
                [Population2,Fitness2] = ...
                    Auxiliray_task_EnvironmentalSelection( ...
                    [Population2,Offspring2,Offspring1],Problem.N,VAR);
                X = X + 1/(Problem.maxFE/Problem.N);
            end
        end
    end
end
