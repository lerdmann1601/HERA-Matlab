function nice_step = compute_nice_step(data_range, target_count)
% COMPUTE_NICE_STEP - Computes a clean {1, 2, 5, 10} * 10^k axis/bin step size.
%
% Syntax:
%   nice_step = compute_nice_step(data_range, target_count)
%
% Description:
%   Rounds data_range / target_count to the nearest human-readable increment from
%   {1, 2, 5, 10} scaled by the appropriate power of ten. Returns 1 safely if
%   either argument is non-finite or non-positive.
%
% Inputs:
%   data_range   - (double) Positive finite span (max - min).
%   target_count - (double) Positive desired number of tick intervals.
%
% Outputs:
%   nice_step    - (double) Clean positive tick/bin step size.
%
% Author: Lukas von Erdmannsdorff

    % Guard against non-finite or non-positive inputs so log10 never yields complex/NaN values.
    if ~isfinite(data_range) || data_range <= 0 || ~isfinite(target_count) || target_count <= 0
        nice_step = 1;
        return;
    end
    % Normalize raw step into mantissa norm_step in [1, 10) and snap at approximate midpoints
    % {1.5, 3.5, 7} between {1, 2, 5, 10} for clean decimal ticks/bins aligned to [0, 1] and [0, 2].
    raw_step = data_range / target_count;
    power = 10^floor(log10(raw_step));
    norm_step = raw_step / power;
    if norm_step < 1.5
        nice_step = 1 * power;
    elseif norm_step < 3.5
        nice_step = 2 * power;
    elseif norm_step < 7
        nice_step = 5 * power;
    else
        nice_step = 10 * power;
    end
end
