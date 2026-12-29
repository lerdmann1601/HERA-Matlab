function results = run_ranking(varargin)
% RUN_RANKING - Python package wrapper exposing HERA.run_ranking.
%
% Syntax:
%   results = run_ranking(userInput)
%   run_ranking(userInput)
%
% Description:
%   Exposes HERA.run_ranking at the top level of the compiled Python package.
%   Converts non-vector cell arrays in the returned struct (which matlab_pysdk
%   cannot marshal across the C++/Python boundary) into nested 1-by-N cells.
%
% Inputs:
%   varargin - Forwarded directly to HERA.run_ranking (typically a userInput struct).
%
% Outputs:
%   results  - (struct) Python-safe ranking results struct when requested.
%
% Author: Lukas von Erdmannsdorff

    if nargin >= 1 && isstruct(varargin{1}) && isscalar(varargin{1}) && ~isfield(varargin{1}, 'non_interactive')
        varargin{1}.non_interactive = true;
    end
    if nargout > 0
        results = HERA.run_ranking(varargin{:});
        results = sanitize_for_python(results, '');
    else
        HERA.run_ranking(varargin{:});
    end
end

function val = sanitize_for_python(val, field_name)
    % SANITIZE_FOR_PYTHON - Recursively converts multi-dimensional cell arrays into nested 1-by-N cells.
    if nargin < 2
        field_name = '';
    end
    if isstruct(val)
        fnames = fieldnames(val);
        for idx = 1:numel(val)
            for f = 1:numel(fnames)
                fn = fnames{f};
                val(idx).(fn) = sanitize_for_python(val(idx).(fn), fn);
            end
        end
    elseif iscell(val)
        for idx = 1:numel(val)
            val{idx} = sanitize_for_python(val{idx}, '');
        end
        sz = size(val);
        if ~ismatrix(val)
            nRows = sz(1);
            out = cell(1, nRows);
            otherDims = sz(2:end);
            for r = 1:nRows
                slice = reshape(val(r, :), otherDims);
                out{r} = sanitize_for_python(slice, '');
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
        elseif sz(1) == 1 && sz(2) > 1 && any(strcmp(field_name, {'results_metric1', 'results_metric2', 'results_metric3'}))
            % Ensure N = 2 (1-pair) result tables stay a 2D list-of-rows like N >= 3
            val = {val};
        end
    end
end
