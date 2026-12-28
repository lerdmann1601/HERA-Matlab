function prepared = prepare_data(varargin)
% PREPARE_DATA - Python package wrapper exposing HERA.prepare_data.
%
% Syntax:
%   prepared = prepare_data(inputConfig)
%
% Description:
%   Exposes HERA.prepare_data at the top level of the compiled Python package.
%   Disables interactive prompts (unsupported under matlab_pysdk) and returns a
%   Python-friendly struct combining composite_matrix, diagnostics, and output_files.
%
% Inputs:
%   varargin - Non-empty configuration struct or path to a JSON preparation config file.
%
% Outputs:
%   prepared - (struct) Contains composite_matrix, sanitized diagnostics, and output_files.
%
% Author: Lukas von Erdmannsdorff

    if nargin == 0 || isempty(varargin{1})
        error('HERA:PythonWrapper:InteractiveNotSupported', ...
            ['Interactive mode is not supported via the Python interface. ', ...
             'Pass a configuration dictionary (with custom_data or folderPath/metric_names) ', ...
             'or a path to a JSON preparation configuration file.']);
    end

    if nargout > 0
        [composite_matrix, diagnostics, output_files] = HERA.prepare_data(varargin{1});

        prepared = struct();
        prepared.composite_matrix = composite_matrix;
        prepared.diagnostics = sanitize_for_python(diagnostics);
        prepared.output_files = output_files;
    else
        HERA.prepare_data(varargin{1});
    end
end

function val = sanitize_for_python(val)
    % SANITIZE_FOR_PYTHON - Recursively converts 2D cell arrays into nested 1-by-N cells.
    if isstruct(val)
        fnames = fieldnames(val);
        for idx = 1:numel(val)
            for f = 1:numel(fnames)
                fn = fnames{f};
                val(idx).(fn) = sanitize_for_python(val(idx).(fn));
            end
        end
    elseif iscell(val)
        for idx = 1:numel(val)
            val{idx} = sanitize_for_python(val{idx});
        end
        sz = size(val);
        if sz(1) ~= 1 && sz(2) ~= 1
            if sz(1) == 0 || sz(2) == 0
                val = cell(1, 0);
            else
                nRows = sz(1);
                out = cell(1, nRows);
                for r = 1:nRows
                    out{r} = val(r, :);
                end
                val = out;
            end
        end
    end
end
