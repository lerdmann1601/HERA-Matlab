function str = format_param_value(val, field_name)
% FORMAT_PARAM_VALUE - Formats a single convergence parameter entry for CSV/table display.
%
% Syntax:
%   str = format_param_value(val, field_name)
%
% Description:
%   Formats parameter-sweep entries consistently across convergence CSV exports and
%   overview plot tables, rendering 'range' as '[start-end]', fractional values in
%   (0, 1) with three decimals, and other values with '%d'.
%
% Inputs:
%   val        - (struct) Parameter configuration struct containing field_name (or start/end).
%   field_name - (char) Parameter field name to format (e.g., 'range', 'tol', 'win').
%                (Note: smoothing-window field in config/plot/save_csv is 'sm'.)
%
% Outputs:
%   str        - (char) Formatted display string.
%
% Author: Lukas von Erdmannsdorff

    if strcmp(field_name, 'range')
        str = sprintf('[%d-%d]', val.start, val.end);
    else
        v = val.(field_name);
        if isempty(v)
            str = '-';
        elseif isnumeric(v) && isfinite(v) && mod(v, 1) == 0
            str = sprintf('%d', v);
        elseif isnumeric(v) && v >= 1e-3 && v < 1
            % Fractional tolerances (e.g., 0.01, 0.005) need fixed 3-decimal display.
            str = sprintf('%.3f', v);
        else
            str = sprintf('%g', v);
        end
    end
end
