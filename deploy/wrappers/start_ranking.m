function start_ranking(varargin)
% START_RANKING - Python package wrapper exposing HERA.start_ranking.
%
% Syntax:
%   start_ranking('configFile', 'path/to/config.json')
%   start_ranking('runtest', 'true')
%   start_ranking('convergence', 'true', 'sims', 50)
%   start_ranking('prepare', 'path/to/prepare_config.json')
%   start_ranking('multitask', 'path/to/multitask_config.json')
%   start_ranking(userInputStruct)
%
% Description:
%   Exposes HERA.start_ranking at the top level of the compiled Python package.
%   Rejects interactive-only invocations (unsupported under matlab_pysdk) and
%   disables quit() via 'exitOnComplete', false so MATLAB Runtime never
%   terminates the host Python process or Jupyter kernel.
%
% Inputs:
%   varargin - Either a scalar userInput struct or name-value CLI arguments.
%
% Outputs:
%   None
%
% Author: Lukas von Erdmannsdorff

    if nargin == 0
        error('HERA:PythonWrapper:InteractiveNotSupported', ...
            ['Interactive mode is not supported via the Python interface. ', ...
             'Pass name-value arguments (e.g., ''configFile'', path, ''runtest'', ''true'', ''convergence'', ''true'') ', ...
             'or use run_ranking(config_dict).']);
    end
    if nargin == 1 && isstruct(varargin{1})
        cfg = varargin{1};
        if isscalar(cfg) && ~isfield(cfg, 'non_interactive')
            cfg.non_interactive = true;
        end
        HERA.run_ranking(cfg);
    else
        % Reject interactive-only 'prepare', 'multitask', and 'logPath' options under Python
        for idx = 1:2:(nargin - 1)
            key = varargin{idx};
            if ~(ischar(key) || (isstring(key) && isscalar(key)))
                continue;
            end
            key_str = strtrim(char(key));
            val = varargin{idx + 1};
            if strcmpi(key_str, 'prepare')
                is_scalar_text = ischar(val) || (isstring(val) && isscalar(val));
                if ~is_scalar_text || ~endsWith(strtrim(char(val)), '.json', 'IgnoreCase', true)
                    error('HERA:PythonWrapper:InteractiveNotSupported', ...
                        ['Interactive prepare mode is not supported via the Python interface. ', ...
                         'Pass ''prepare'', ''path/to/prepare_config.json'' or use prepare_data(config_dict).']);
                end
            elseif strcmpi(key_str, 'multitask')
                is_scalar_text = ischar(val) || (isstring(val) && isscalar(val));
                if ~is_scalar_text || ~endsWith(strtrim(char(val)), '.json', 'IgnoreCase', true)
                    error('HERA:PythonWrapper:InteractiveNotSupported', ...
                        ['Interactive multi-task mode is not supported via the Python interface. ', ...
                         'Pass ''multitask'', ''path/to/multitask_config.json'' or use aggregate_tasks(config_dict).']);
                end
            elseif strcmpi(key_str, 'logPath')
                is_scalar_text = ischar(val) || (isstring(val) && isscalar(val));
                if is_scalar_text && strcmpi(strtrim(char(val)), 'interactive')
                    error('HERA:PythonWrapper:InteractiveNotSupported', ...
                        ['Interactive logPath selection is not supported via the Python interface. ', ...
                         'Pass an explicit directory path instead.']);
                end
            end
        end
        HERA.start_ranking(varargin{:}, 'exitOnComplete', false);
    end
end
