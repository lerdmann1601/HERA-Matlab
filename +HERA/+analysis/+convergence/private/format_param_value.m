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
%
% Outputs:
%   str        - (char) Formatted display string.
%
% Author: Lukas von Erdmannsdorff

    if strcmp(field_name, 'range')
        str = sprintf('[%d-%d]', val.start, val.end);
    else
        v = val.(field_name);
        if v > 0 && v < 1
            str = sprintf('%.3f', v);
        else
            str = sprintf('%d', v);
        end
    end
end
