classdef APSEACRD < ALGORITHM
% <2026> <multi> <real/integer/label/binary/permutation> <constrained>
% APSEA with CRD-based infeasible-solution ranking
% alpha --- 0.05 --- Minimum ratio of feasible solutions in Population1
% beta  --- 0.05 --- Minimum change rate of objectives in Population1
% cp    ---    5 --- Decrease trend of the dynamic constraint boundary
%
% To use another ranking method, copy this folder and replace the CRD
% suffix in the folder name, algorithm file name, and classdef name
% with CVSum, CVMax, RankSum, or RankMax.
% Only Population1, APSEA's original constrained population, uses the
% selected ranker. Population2 and its unconstrained/epsilon-relaxed
% selection remain unchanged.

%------------------------------- Reference --------------------------------
% Y. Tian, R. Wang, Y. Zhang, and X. Zhang. Adaptive population sizing for
% multi-population based constrained multi-objective optimization.
% Neurocomputing, 2025: 129296.
%--------------------------------------------------------------------------

    methods
        function main(Algorithm,Problem)
            [alpha,beta,cp] = Algorithm.ParameterSet(0.05,0.05,5);

            Population1 = Problem.Initialization();
            Population2 = Problem.Initialization();
            [Population1,Fitness1] = EnvironmentalSelection_CDP( ...
                Population1,Problem.N,Algorithm);
            Fitness2 = CalFitness(Population2.objs);

            last_gen = 20;
            ideal_points = zeros(ceil(Problem.maxFE/Problem.N),Problem.M);
            nadir_points = zeros(ceil(Problem.maxFE/Problem.N),Problem.M);
            epsilon0 = max(sum(max(0,Population2.cons),2));
            if epsilon0 == 0
                epsilon0 = 1;
            end
            gen = 1;

            while Algorithm.NotTerminated(Population1)
                FR = mean(sum(max(Population1.cons,0),2)==0);
                ideal_points(gen,:) = min(Population1.objs,[],1);
                nadir_points(gen,:) = max(Population1.objs,[],1);
                if gen > last_gen
                    max_change = calc_maxchange( ...
                        ideal_points,nadir_points,gen,last_gen);
                end

                if FR <= alpha || gen <= last_gen
                    N = max(ceil(Problem.N/2*(1-log2(1+FR)) + ...
                        Problem.N/2*(1-log2(1+Problem.FE/Problem.maxFE))),2);
                    MatingPool1 = TournamentSelection(2,Problem.N,Fitness1);
                    MatingPool2 = TournamentSelection(2,N,Fitness2);
                    Offspring1 = OperatorGA(Problem,Population1(MatingPool1));
                    Offspring2 = OperatorGA(Problem,Population2(MatingPool2));
                    [Population1,Fitness1] = EnvironmentalSelection_CDP( ...
                        [Population1,Offspring1,Offspring2], ...
                        Problem.N,Algorithm);
                    [Population2,Fitness2] = ...
                        EnvironmentalSelection_noConstrained( ...
                        [Population2,Offspring1,Offspring2],N);

                elseif max_change > beta
                    epsilon = ReduceBoundary(epsilon0,gen, ...
                        ceil(Problem.maxFE/Problem.N)-1,cp);
                    N = max(ceil(Problem.N/2*(1-log2(1+FR)) + ...
                        Problem.N/2*(1-log2(1+Problem.FE/Problem.maxFE))),2);
                    MatingPool1 = TournamentSelection(2,Problem.N,Fitness1);
                    MatingPool2 = TournamentSelection(2,N,Fitness2);
                    Offspring1 = OperatorGA(Problem,Population1(MatingPool1));
                    Offspring2 = OperatorGA(Problem,Population2(MatingPool2));
                    [Population1,Fitness1] = EnvironmentalSelection_CDP( ...
                        [Population1,Offspring1,Offspring2], ...
                        Problem.N,Algorithm);
                    [Population2,Fitness2] = EnvironmentalSelection_Epsilon( ...
                        [Population2,Offspring1,Offspring2],N,epsilon);
                else
                    MatingPool1 = TournamentSelection(2,Problem.N,Fitness1);
                    Offspring1 = OperatorGA(Problem,Population1(MatingPool1));
                    [Population1,Fitness1] = EnvironmentalSelection_CDP( ...
                        [Population1,Offspring1],Problem.N,Algorithm);
                end
                gen = gen + 1;
            end
        end
    end
end

function max_change = calc_maxchange(ideal_points,nadir_points,gen,last_gen)
% Calculate the maximum rate of change of objectives.

    delta_value = 1e-6*ones(1,size(ideal_points,2));
    rz = abs((ideal_points(gen,:) - ideal_points(gen-last_gen+1,:)) ./ ...
        max(ideal_points(gen-last_gen+1,:),delta_value));
    nrz = abs((nadir_points(gen,:) - nadir_points(gen-last_gen+1,:)) ./ ...
        max(nadir_points(gen-last_gen+1,:),delta_value));
    max_change = max([rz,nrz]);
end

function epsn = ReduceBoundary(eF,k,MaxK,cp)
% Update the epsilon constraint boundary.

    z = 1e-8;
    Nearzero = 1e-15;
    B = MaxK./power(log((eF+z)./z),1.0./cp);
    B(B==0) = B(B==0)+Nearzero;
    f = eF.*exp(-(k./B).^cp);
    tmp = find(abs(f-z)<Nearzero);
    f(tmp) = f(tmp).*0+z;
    epsn = f-z;
    epsn(epsn<=0) = 0;
end
