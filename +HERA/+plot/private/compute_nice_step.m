function nice_step = compute_nice_step(data_range, target_count)
% COMPUTE_NICE_STEP - Computes a clean {1, 2, 5, 10} * 10^k axis/bin step size.
%
% Syntax:
%   nice_step = compute_nice_step(data_range, target_count)
%
% Author: Lukas von Erdmannsdorff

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
