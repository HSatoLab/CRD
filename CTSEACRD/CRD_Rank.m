function C2 = CRD_Rank(Population,Infeasible,nSelect)
%CRD_RANK Constraint Representative Depth (CRD)
%
%   C2 = CRD_Rank(Population,Infeasible,nSelect)
%
% Population is the complete candidate population.
% Infeasible contains all infeasible solutions in Population, in the same order.
% nSelect specifies how many solutions to select sequentially.
% C2 contains one rank per infeasible solution.
% Unselected solutions receive subsequent ranks in their original order.
%
% CRD sequentially selects infeasible solutions using
%
%       P -> D -> G -> random tie-breaking
%
% P: Representative profile.
%    The best rank for each active constraint after adding the candidate,
%    sorted in descending order and minimized lexicographically.
%
% D: Representative depth.
%    sum_{j in A} |{y in S : r_j(x) < r_j(y)}| / |S|.
%    Larger values are preferred. This criterion is skipped when S is empty.
%
% G: Similarity-adjusted rank sum.
%    sum_{j in A} w_j r_j(x). Smaller values are preferred.
%
% A denotes the active constraint set, and S denotes the selected set.
% Each criterion resolves ties remaining after the preceding criterion.
%
% Ranking uses constraint information and requires no problem-dependent
% tuning thresholds.
%
% Representative-depth counts are updated incrementally after each
% selection. This is equivalent to recomputing representative depth from
% all selected solutions. With a fixed number of active constraints,
% sequential selection takes quadratic time in the worst case.

    nI = length(Infeasible);
    C2 = zeros(nI,1);
    if nI == 0
        return;
    end

    if nargin < 3 || isempty(nSelect)
        nSelect = nI;
    end
    if ~isnumeric(nSelect) || ~isscalar(nSelect) || ~isreal(nSelect) || ...
            ~isfinite(nSelect) || nSelect<0 || nSelect~=floor(nSelect)
        error('CRD_Rank:InvalidSelectionSize', ...
            'nSelect must be a finite nonnegative integer scalar.');
    end
    nSelect = min(nSelect,nI);

    %% Constraint ranks for the complete environmental pool
    PopCon = Population.cons;
    if isempty(PopCon)
        error('CRD_Rank:InvalidInfeasibleSubset', ...
            'Infeasible is nonempty although Population has no constraints.');
    end

    Invalid        = ~isfinite(real(PopCon)) | imag(PopCon)~=0;
    InfeasibleMask = any(Invalid | real(PopCon)>0,2);
    if nnz(InfeasibleMask) ~= nI
        error('CRD_Rank:InvalidInfeasibleSubset', ...
            ['Infeasible must contain every globally infeasible candidate ', ...
             'from Population in the original order.']);
    end

    RankAll = ConstraintMidranks(PopCon);
    RankI   = RankAll(InfeasibleMask,:);

    %% Similarity weights and similarity-adjusted rank sum
    Weight = SimilarityWeights(RankI);
    GlobalCompatibility = RankI * Weight;

    %% Sequential CRD ranking
    C2 = SelectInfeasibleCRD(RankI,GlobalCompatibility,nSelect);
end

%% ------------------------------------------------------------------------
function RankActive = ConstraintMidranks(PopCon)
% Satisfaction rank 0; positive violations receive one-based midranks.

    [nSol,nCon] = size(PopCon);
    RankMatrix  = zeros(nSol,nCon);
    if nSol==0 || nCon==0
        RankActive = zeros(nSol,0);
        return;
    end

    Invalid   = ~isfinite(real(PopCon)) | imag(PopCon)~=0;
    Violation = max(0,real(PopCon));
    Violation(Invalid) = inf;

    for j = 1:nCon
        Violating = find(Violation(:,j)>0);
        nViolating = numel(Violating);
        if nViolating == 0
            continue;
        end

        [SortedValue,Order] = sort(Violation(Violating,j),'ascend');
        First = 1;
        while First <= nViolating
            Last = First;
            while Last<nViolating && SortedValue(Last+1)==SortedValue(First)
                Last = Last + 1;
            end
            RankMatrix(Violating(Order(First:Last)),j) = (First+Last)/2;
            First = Last + 1;
        end
    end

    % Active-column convention of CRD.
    Active = any(RankMatrix~=RankMatrix(1,:),1);
    RankActive = RankMatrix(:,Active);
end

%% ------------------------------------------------------------------------
function Weight = SimilarityWeights(RankI)
% Positive-Pearson inverse-similarity-degree weights.

    nCon = size(RankI,2);
    if nCon == 0
        Weight = zeros(0,1);
        return;
    elseif nCon == 1
        Weight = 1;
        return;
    end

    Centered = RankI - mean(RankI,1);
    NormValue = sqrt(sum(Centered.^2,1));

    Similarity = (Centered'*Centered) ./ (NormValue'*NormValue);
    Similarity(~isfinite(Similarity)) = 0;
    Similarity = max(0,min(1,Similarity));
    Similarity(1:nCon+1:end) = 1;

    RawWeight = 1 ./ sum(Similarity,2);
    Weight = nCon .* RawWeight ./ sum(RawWeight);
end

%% ------------------------------------------------------------------------
function C2 = SelectInfeasibleCRD(RankI,GlobalCompatibility,nSelect)

    nI   = size(RankI,1);
    nCon = size(RankI,2);
    C2   = zeros(nI,1);

    Selected       = false(nI,1);
    BestRank       = inf(1,nCon);
    BetterCount    = zeros(nI,nCon);
    RandomPriority = [];

    for t = 1:nSelect
        Tied = find(~Selected);

        %% P: Representative profile
        if nCon>0 && numel(Tied)>1
            FirstProfile = sort(min(RankI(Tied,:),BestRank),2,'descend');
            Tied = Tied(LexicographicMinimumRows(FirstProfile));
        end

        %% D: Representative depth
        nSelected = t-1;
        if nCon>0 && nSelected>0 && numel(Tied)>1
            Score = sum(BetterCount(Tied,:)./nSelected,2);
            Tied = Tied(Score==max(Score));
        end

        %% G: Similarity-adjusted rank sum
        if nCon>0 && numel(Tied)>1
            Score = GlobalCompatibility(Tied);
            Tied = Tied(Score==min(Score));
        end

        %% Final random tie-break without advancing global RNG
        if numel(Tied)>1
            if isempty(RandomPriority)
                SavedRNG = rng;
                RandomOrder = randperm(nI);
                rng(SavedRNG);
                RandomPriority = zeros(nI,1);
                RandomPriority(RandomOrder) = 1:nI;
            end
            [~,LocalBest] = min(RandomPriority(Tied));
            Chosen = Tied(LocalBest);
        else
            Chosen = Tied(1);
        end

        C2(Chosen) = t;
        Selected(Chosen) = true;

        if nCon>0
            BestRank = min(BestRank,RankI(Chosen,:));
            BetterCount = BetterCount + double(RankI < RankI(Chosen,:));
        end
    end

    Remaining = find(~Selected);
    C2(Remaining) = (nSelect+1:nI)';
end

%% ------------------------------------------------------------------------
function IsMinimum = LexicographicMinimumRows(A)
% Return all rows attaining the lexicographically smallest row of A.

    IsMinimum = true(size(A,1),1);
    for j = 1:size(A,2)
        BestValue = min(A(IsMinimum,j));
        IsMinimum = IsMinimum & A(:,j)==BestValue;
        if nnz(IsMinimum)<=1
            break;
        end
    end
end
