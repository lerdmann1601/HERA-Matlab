function start_ranking(varargin)
% START_RANKING - Python package wrapper exposing HERA.start_ranking.
%
% Syntax:
%   start_ranking('configFile', 'path/to/config.json')
%   start_ranking('runtest', 'true')
%   start_ranking('convergence', 'true', 'sims', 50)
%   start_ranking('prepare', 'path/to/prepare_config.json')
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
        HERA.run_ranking(varargin{1});
    else
        % Reject interactive 'prepare' mode (only JSON config files are supported under Python)
        for idx = 1:2:(nargin - 1)
            if (ischar(varargin{idx}) || (isstring(varargin{idx}) && isscalar(varargin{idx}))) ...
                    && strcmpi(strtrim(char(varargin{idx})), 'prepare')
                prep_val = char(string(varargin{idx + 1}));
                if ~endsWith(prep_val, '.json', 'IgnoreCase', true)
                    error('HERA:PythonWrapper:InteractiveNotSupported', ...
                        ['Interactive prepare mode is not supported via the Python interface. ', ...
                         'Pass ''prepare'', ''path/to/prepare_config.json'' or use prepare_data(config_dict).']);
                end
            end
        end
        HERA.start_ranking(varargin{:}, 'exitOnComplete', false);
    end
end
