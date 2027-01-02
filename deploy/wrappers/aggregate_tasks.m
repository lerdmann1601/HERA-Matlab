function results = aggregate_tasks(varargin)
% AGGREGATE_TASKS - Python package wrapper exposing HERA.aggregate_tasks.
%
% Syntax:
%   results = aggregate_tasks(inputConfig)
%   aggregate_tasks(inputConfig)
%
% Description:
%   Exposes HERA.aggregate_tasks at the top level of the compiled Python package.
%   Rejects interactive invocations (unsupported under matlab_pysdk), combines
%   results and output_files into a single return struct when requested, and
%   recursively converts non-scalar struct arrays (such as summary and tasks),
%   multi-dimensional cell arrays, and string arrays into Python-safe MATLAB
%   types that marshal cleanly across the C++/Python boundary.
%
% Inputs:
%   varargin - Non-empty configuration struct or path to a JSON multi-task config file.
%
% Outputs:
%   results  - (struct) Python-safe multi-task aggregation results struct (including
%              output_files) when requested.
%
% Author: Lukas von Erdmannsdorff

    if nargin == 0 || isempty(varargin{1})
        error('HERA:PythonWrapper:InteractiveNotSupported', ...
            ['Interactive mode is not supported via the Python interface. ', ...
             'Pass a configuration dictionary (with tasks specifying folderPath/custom_data, ', ...
             'result_path, or in-memory rank structs) or a path to a JSON multi-task configuration file.']);
    end

    if nargout > 0
        [results, output_files] = HERA.aggregate_tasks(varargin{1});
        results.output_files = output_files;
        results = sanitize_for_python(results);
    else
        HERA.aggregate_tasks(varargin{1});
    end
end

function val = sanitize_for_python(val)
% SANITIZE_FOR_PYTHON - Converts non-scalar struct arrays, 2D+ cells, and strings to Python-safe types.
%
% Description:
%   MATLAB Compiler SDK (matlab_pysdk) cannot directly marshal non-scalar struct arrays
%   (such as results.summary [N x 1] or results.tasks [T x 1]), multi-dimensional cell
%   arrays, or string arrays across the C++/Python boundary. Recursively converts them
%   into nested 1-by-K cell arrays of scalar structs/chars so Python receives clean
%   list[dict] and list[str] objects.
%
% Inputs:
%   val - Arbitrary MATLAB value from HERA.aggregate_tasks outputs.
%
% Outputs:
%   val - Python-marshalable equivalent preserving all scalar structs and numeric arrays.
    if isstruct(val)
        if isempty(val)
            val = cell(1, 0);
        elseif isscalar(val)
            fnames = fieldnames(val);
            for f = 1:numel(fnames)
                fn = fnames{f};
                val.(fn) = sanitize_for_python(val.(fn));
            end
        else
            nElem = numel(val);
            out = cell(1, nElem);
            for idx = 1:nElem
                out{idx} = sanitize_for_python(val(idx));
            end
            val = out;
        end
    elseif iscell(val)
        for idx = 1:numel(val)
            val{idx} = sanitize_for_python(val{idx});
        end
        sz = size(val);
        if ~ismatrix(val)
            nRows = sz(1);
            out = cell(1, nRows);
            otherDims = sz(2:end);
            for r = 1:nRows
                slice = reshape(val(r, :), otherDims);
                out{r} = sanitize_for_python(slice);
            end
            val = out;
        elseif sz(1) ~= 1 && sz(2) ~= 1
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
    elseif isstring(val)
        if isempty(val)
            val = cell(1, 0);
        elseif isscalar(val)
            val = char(val);
        else
            val = sanitize_for_python(cellstr(val));
        end
    end
end
