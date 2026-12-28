function str = format_param_value(val, field_name)
% FORMAT_PARAM_VALUE - Formats a single convergence parameter entry for CSV/table display.
%
% Syntax:
%   str = format_param_value(val, field_name)
%
% Author: Lukas von Erdmannsdorff

    if strcmp(field_name, 'range')
        str = sprintf('[%d-%d]', val.start, val.end);
    else
        v = val.(field_name);
        if abs(v) < 1 && v > 0
            str = sprintf('%.3f', v);
        else
            str = sprintf('%d', v);
        end
    end
end
