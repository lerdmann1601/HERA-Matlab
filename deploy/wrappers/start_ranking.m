function start_ranking(varargin)
    % Wrapper to expose HERA.start_ranking at the top level of the Python package.
    % Disables quit() so MATLAB Runtime never terminates the host Python process/kernel.
    if nargin == 0
        error('HERA:PythonWrapper:InteractiveNotSupported', ...
            ['Interactive mode is not supported via the Python interface. ', ...
             'Pass name-value arguments (e.g., ''configFile'', path, ''runtest'', ''true'', ''convergence'', ''true'') ', ...
             'or use run_ranking(config_dict).']);
    end
    if nargin == 1 && isstruct(varargin{1})
        HERA.run_ranking(varargin{1});
    else
        HERA.start_ranking(varargin{:}, 'exitOnComplete', false);
    end
end
