function borda_results = borda_ranking(all_permutation_ranks, dataset_names)
% BORDA_RANKING - Calculates a consensus score and rank from multiple ranking results.
%
% Syntax:
%   borda_results = borda_ranking(all_permutation_ranks, dataset_names)
%
% Description:
%   This function uses a normalized Borda count method to determine a stable, overall rank from the results of multiple hierarchy permutations.
%
% Workflow:
%   1.  Point Assignment: For each permutation, awards Borda points based on rank (Rank 1 = N-1 points, Rank N = 0 points).
%   2.  Aggregation: Sums the points for each dataset across all permutations.
%   3.  Normalization: Normalizes the total score to a 0-100% scale, where 100% is a unanimous first place.
%   4.  Final Ranking: Sorts datasets by their normalized score to determine the final consensus rank.
%   5.  Distribution Analysis: Calculates the frequency distribution of ranks (e.g., how often a dataset was Rank 1, 2, etc.) for visualization.
%
% Inputs:
%   all_permutation_ranks - Matrix [num_datasets, num_permutations] with the ranks from each analysis.
%   dataset_names         - Cell array with the names of the datasets.
%
% Outputs:
%   borda_results         - Struct with the consensus score (`.score`), final rank (`.rank`),
%                           exact tie diagnostics (`.has_ties`, `.tied_mask`), rank distribution
%                           (`.rank_distribution`), and dataset names (`.dataset_names`).
%
% Author: Lukas von Erdmannsdorff

arguments
    all_permutation_ranks (:,:) double
    dataset_names (1,:) cell
end

    %% 1. Point Assignment (Borda Count)
    [num_datasets, num_perms] = size(all_permutation_ranks);
    if numel(dataset_names) ~= num_datasets || ...
            (~isempty(all_permutation_ranks) && ...
             (~isreal(all_permutation_ranks) || any(~isfinite(all_permutation_ranks), 'all') || ...
              any(all_permutation_ranks ~= floor(all_permutation_ranks), 'all') || ...
              any(all_permutation_ranks < 1 | all_permutation_ranks > num_datasets, 'all')))
        lang = HERA.get_language();
        error('HERA:BordaRanking:InvalidInput', lang.errors.borda_invalid_input, num_datasets, num_datasets);
    end
    
    % Point assignment (Borda Count). Rank 1 -> N-1 points, ..., Rank N -> 0 points.
    points_per_rank = (num_datasets - 1):-1:0;
    
    %% 2. Aggregation
    % Calculate total points per dataset
    total_points = zeros(num_datasets, 1);
    for d = 1:num_datasets
        for p = 1:num_perms
            rank_of_d = all_permutation_ranks(d, p);
            total_points(d) = total_points(d) + points_per_rank(rank_of_d);
        end
    end
    
    %% 3. Normalization
    % Maximum achievable score (for normalization)
    max_possible_points = (num_datasets - 1) * num_perms;
    
    % Calculate the final "consensus score" as a percentage
    if max_possible_points == 0
        % Occurs when N == 1 or num_perms == 0; return unanimous 100% and avoid 0/0 NaN.
        borda_score = repmat(100, num_datasets, 1);
    else
        borda_score = (total_points / max_possible_points) * 100;
    end
    
    %% 4. Final Ranking & Tie Diagnostics
    % Final ranking based on the score (exact ties preserve deterministic input order)
    [~, sorted_indices] = sort(borda_score, 'descend');
    final_borda_rank = zeros(num_datasets, 1);
    final_borda_rank(sorted_indices) = 1:num_datasets;

    % Detect exact Borda score ties for transparent downstream reporting
    % Round to 9 decimals to suppress IEEE-754 division drift so mathematically equal scores tie reliably.
    rounded_scores = round(borda_score, 9);
    tied_mask = false(num_datasets, 1);
    for d = 1:num_datasets
        tied_mask(d) = sum(rounded_scores == rounded_scores(d)) > 1;
    end
    has_ties = any(tied_mask);

    %% 5. Distribution Analysis & Result Assembly

    % Calculate rank distribution for the lollipop plot
    % Stores how often each dataset achieved each rank
    rank_distribution = cell(num_datasets, 1);
    for d = 1:num_datasets
        all_ranks_for_dataset = all_permutation_ranks(d, :);
        unique_ranks = unique(all_ranks_for_dataset);
        
        counts = zeros(size(unique_ranks));
        for k = 1:numel(unique_ranks)
            counts(k) = sum(all_ranks_for_dataset == unique_ranks(k));
        end
        % Ensure both vectors are concatenated as column vectors
        rank_distribution{d} = [unique_ranks(:), counts(:)];
    end
    
    % Bundle results
    borda_results = struct();
    borda_results.score = borda_score;
    borda_results.rank = final_borda_rank;
    borda_results.has_ties = has_ties;
    borda_results.tied_mask = tied_mask;
    borda_results.rank_distribution = rank_distribution;
    borda_results.dataset_names = dataset_names;
end