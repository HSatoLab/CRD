# CRD

CRD (Constraint Representative Depth) is a MATLAB implementation of an adaptive constraint-wise ranking method for infeasible solutions in constrained multi-objective optimization. It compares candidates using the representative profile, representative depth, and similarity-adjusted rank sum.

This repository provides CRD integrated into four evolutionary algorithms: NSGA-II, APSEA, C-TSEA, and MTCMO.

This code is designed to work with the [PlatEMO](https://github.com/BIMK/PlatEMO) platform for evolutionary multi-objective optimization.

## Keywords

MATLAB, PlatEMO, evolutionary algorithms, multi-objective optimization, constrained optimization, constraint-wise ranking, infeasible solutions

## How to run

1. Download [PlatEMO](https://github.com/BIMK/PlatEMO/releases).

2. Copy the APSEACRD, CTSEACRD, MTCMOCRD, and NSGAIICRD directories into "Algorithms/Multi-objective optimization".

3. Run APSEACRD, CTSEACRD, MTCMOCRD, or NSGAIICRD in the same manner as other algorithms in PlatEMO.

## Paper
H. Sato and S. Zapotecas-Martínez, ``Constraint Representative Depth: Adaptive Constraint-Wise Ranking for Constrained Multi-Objective Evolutionary Optimization,'' *IEEE Access*, vol. 14, pp. 193094–193110, 2026.  
https://ieeexplore.ieee.org/document/11831137

```
@ARTICLE{11831137,
  author={Sato, Hiroyuki and Zapotecas-Martínez, Saúl},
  journal={IEEE Access},
  title={Constraint Representative Depth: Adaptive Constraint-Wise Ranking for Constrained Multi-Objective Evolutionary Optimization},
  year={2026},
  volume={14},
  number={},
  pages={193094-193110},
  keywords={Constrained multi-objective optimization;Evolutionary computation;Constraint handling;Infeasible solution ranking},
  doi={10.1109/ACCESS.2026.3761302}}
```
