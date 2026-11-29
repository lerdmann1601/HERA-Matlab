function parfor_limit = get_parfor_limit(config)
% GET_PARFOR_LIMIT - Determines the effective worker limit for parfor loops.
%
% Syntax:
%   parfor_limit = HERA.run.get_parfor_limit(config)
%
% Description:
%   Centralizes worker-limit resolution across all parallel bootstrap and power
%   analysis routines. Respects config.num_workers if specified as a positive
%   numeric value, caps it against the active parallel pool size (if accessible),
%   and returns a finite integer suitable for parfor (i = 1:N, parfor_limit).
%
% Inputs:
%   config       - (struct) Configuration struct optionally containing .num_workers.
%
% Outputs:
%   parfor_limit - (double) Finite positive integer specifying max parallel workers.
%
% Example:
%   M = HERA.run.get_parfor_limit(config);
%   parfor (b = 1:num_batches, M)
%
% Author: Lukas von Erdmannsdorff

    arguments
        config (1,1) struct
    end

    % 1. Detect active parallel pool size (safe when called on workers or without PCT)
    current_pool_size = Inf;
    try
        pool = gcp('nocreate');
        if ~isempty(pool)
            current_pool_size = pool.NumWorkers;
        end
    catch
        % Accessing pool properties (like NumWorkers) is not allowed on workers;
        % fall back to Inf so config.num_workers (if set) is still respected.
    end

    % 2. Apply user-configured worker cap if provided
    if isfield(config, 'num_workers') && isnumeric(config.num_workers) && ~isempty(config.num_workers) ...
            && isfinite(config.num_workers(1)) && config.num_workers(1) > 0
        parfor_limit = min(current_pool_size, config.num_workers(1));
    else
        parfor_limit = current_pool_size;
    end

    % 3. Enforce a finite positive integer value for MATLAB's parfor second argument
    if ~isfinite(parfor_limit)
        parfor_limit = 500;
    end
    parfor_limit = double(int32(max(1, round(parfor_limit))));
end
