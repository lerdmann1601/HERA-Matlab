function [selected_B, elbow_indices] = find_elbow_point(x_values, y_values)
% FIND_ELBOW_POINT - Vectorized "Knee/Elbow" detection using Max Distance method.
%
% Syntax:
%   [selected_B, elbow_indices] = HERA.stats.find_elbow_point(x_values, y_values)
%
% Description:
%   Determines the optimal cutoff point (Elbow) for one or multiple stability curves.
%   It calculates the point of maximum perpendicular distance to the line connecting
%   the start and end of the curve.
%
%   Efficiency Note:
%   This implementation is fully vectorized using matrix operations. It processes
%   multiple curves (columns) simultaneously without 'for' loops, which is 
%   significantly faster for high-dimensional stability checks.
%
% Workflow:
%   1. Standardize x_values and y_values into [N x M] matrix format (with short-curve guards).
%   2. Replace non-finite entries with finite surrogates and min-max normalize columns and x.
%   3. Compute perpendicular distances from each point to the start-to-end chord via 2D cross product.
%   4. Select per-curve max-distance elbows (applying flat and all-nonfinite overrides) and take max B.
%
% Inputs:
%   x_values      - Vector of x-axis values (B-steps). [N x 1]
%   y_values      - Stability metrics. Can be Vector [N x 1], Matrix [N x M], or Cell.
%
% Outputs:
%   selected_B    - The single optimal B (Maximum of all individual elbows).
%   elbow_indices - Indices of the elbow points for each curve [1 x M].
%
% Author: Lukas von Erdmannsdorff

    %% 1. Input Standardization (Ensure Matrix Format)
    x_values = x_values(:); % Ensure Column [N x 1]
    n_points = length(x_values);
    
    % Handle different input types -> Convert to Matrix [N x NumCurves]
    if iscell(y_values)
        % Columnize each cell so row-vector cells stack as curves rather than concatenating horizontally.
        try
            y_cols = cellfun(@(v) v(:), y_values(:)', 'UniformOutput', false);
            Y = [y_cols{:}];
        catch
            % Throw on mismatched cell vector lengths
            lang = HERA.get_language();
            error('HERA:Elbow:DimensionMismatch', '%s', lang.errors.elbow_dim_mismatch);
        end
    elseif n_points == 1 && ismatrix(y_values) && size(y_values, 1) == 1
        % Preserve [1 x M] multi-curve orientation when only a single B-step exists (e.g., B_start == B_end)
        Y = y_values;
    elseif ismatrix(y_values) && ~isvector(y_values)
        % Matrix: Auto-detect orientation
        [r, c] = size(y_values);
        if r == n_points
            Y = y_values;       % Already [N x M]
        elseif c == n_points
            Y = y_values';      % Transpose to [N x M]
        else
            lang = HERA.get_language();
            error('HERA:Elbow:DimensionMismatch', '%s', lang.errors.elbow_dim_mismatch);
        end
    else
        % Single Vector
        Y = y_values(:);
    end

    if ~isempty(Y) && n_points > 0 && size(Y, 1) ~= n_points
        lang = HERA.get_language();
        error('HERA:Elbow:DimensionMismatch', '%s', lang.errors.elbow_dim_mismatch);
    end
    
    % Check for empty or too short data (guard both x_values and Y)
    if n_points < 2 || size(Y, 1) < 2
        if isempty(x_values)
            selected_B = NaN;
        else
            selected_B = max(x_values);
        end
        if isempty(Y)
            elbow_indices = zeros(1, 0);
        else
            elbow_indices = ones(1, size(Y, 2));
        end
        return;
    end

    %% 2. Vectorized Normalization (Min-Max Scaling)
    % We normalize columns independently to [0, 1] range to make distance geometric.
    % Guard against Inf / NaN values (e.g., degenerate stability curves where med == 0 && iqr > 0)
    % without altering finite curves.
    all_nonfinite = false(1, size(Y, 2));
    if any(~isfinite(Y), 'all')
        for c = 1:size(Y, 2)
            col = Y(:, c);
            if any(~isfinite(col))
                fin_mask = isfinite(col);
                if ~any(fin_mask)
                    all_nonfinite(c) = true;
                    % Finite zero placeholder keeps min-max scaling NaN-free; overridden by all_nonfinite in Section 4.
                    Y(:, c) = 0;
                else
                    max_fin = max(col(fin_mask));
                    min_fin = min(col(fin_mask));
                    % Guarantee strictly positive margin even if all finite points are identical.
                    span_fin = max(1, max_fin - min_fin);
                    % Treat +Inf and NaN as maximally unstable (upper extreme of a decaying stability curve)
                    % and -Inf as lower extreme so scaling stays finite without inducing false early elbows.
                    col(isinf(col) & col > 0) = max_fin + span_fin;
                    col(isinf(col) & col < 0) = min_fin - span_fin;
                    col(isnan(col)) = max_fin + span_fin;
                    Y(:, c) = col;
                end
            end
        end
    end

    min_vals = min(Y, [], 1);
    max_vals = max(Y, [], 1);
    ranges   = max_vals - min_vals;
    
    % Handle Flat Lines (Range = 0)
    % If a curve is perfectly flat, the "elbow" is conventionally the start (Index 1).
    % We set range to 1 to avoid Div/0, result will be 0 everywhere.
    is_flat = ranges == 0;
    ranges(is_flat) = 1; 
    
    % Normalize Y matrix: [N x M]
    Y_norm = (Y - min_vals) ./ ranges;
    
    % Normalize X vector: [N x 1] -> Replicate to [N x M] via implicit expansion later
    x_min = min(x_values);
    x_range = max(x_values) - x_min;
    % Prevent 0/0 NaN when all x_values are identical.
    if x_range == 0, x_range = 1; end
    X_norm = (x_values - x_min) / x_range;
    
    %% 3. Vectorized Geometric Distance Calculation
    % Line P1 -> P_end
    % Start Points (Normalized): (0, Y_norm(1,:))
    % End Points   (Normalized): (1, Y_norm(end,:))
    
    % Vector connecting Start to End for each curve: [1 x M] (dX is always 1)
    % vec_line = [dX; dY]
    % Assumes x_values is monotonically sorted so X_norm(1) = 0 and X_norm(end) = 1;
    % also guarantees line_norm >= 1 (never dividing by zero in distances).
    line_vec_x = 1; 
    line_vec_y = Y_norm(end, :) - Y_norm(1, :); % [1 x M]
    
    % Norm of the line vector (Hypotenuse length): sqrt(1^2 + dy^2)
    line_norm = sqrt(line_vec_x^2 + line_vec_y.^2); % [1 x M]
    
    % Vectors from Start Point to Every Point P_i
    % P_i = (X_norm(i), Y_norm(i,:))
    % Vec_P = [X_norm(i) - 0; Y_norm(i,:) - Y_norm(1,:)]
    vec_p_x = X_norm;                     % [N x 1]
    vec_p_y = Y_norm - Y_norm(1, :);      % [N x M]
    
    % 2D Cross Product (Determinant Area)
    % |x1*y2 - x2*y1|
    % Here: vec_p_x * line_vec_y - vec_p_y * line_vec_x
    % Broadcasting: [N x 1] * [1 x M] - [N x M] * 1
    cross_prod = abs(vec_p_x .* line_vec_y - vec_p_y .* line_vec_x); % [N x M]
    
    % Perpendicular Distance = Area / Base_Length
    distances = cross_prod ./ line_norm; % [N x M] ./ [1 x M]
    
    %% 4. Selection
    % Find index of max distance for each column
    [~, elbow_indices] = max(distances, [], 1); % [1 x M]
    
    % Correction for flat lines: If curve was flat, force index 1
    elbow_indices(is_flat) = 1;
    % Conservative fallback for completely non-finite curves: select maximum B
    % ORDERING INVARIANT: Must run AFTER is_flat because all-nonfinite columns are zeroed
    % in Section 2 (setting is_flat == true); reversing these lines would wrongly return index 1.
    elbow_indices(all_nonfinite) = size(Y, 1);
    
    % Determine the conservative global B (Maximum of all elbows)
    % We wait until the SLOWEST metric has stabilized.
    if isempty(elbow_indices)
        idx_final = 1;
    else
        idx_final = max(elbow_indices);
    end
    
    selected_B = x_values(idx_final);
end
