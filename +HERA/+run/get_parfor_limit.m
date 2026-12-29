function [parfor_limit, active_workers] = get_parfor_limit(config)
% GET_PARFOR_LIMIT - Determines the effective worker limit for parfor loops.
%
% Syntax:
%   parfor_limit = HERA.run.get_parfor_limit(config)
%   [parfor_limit, active_workers] = HERA.run.get_parfor_limit(config)
%
% Description:
%   Centralizes worker-limit resolution across all parallel bootstrap and power
%   analysis routines. Respects config.num_workers if specified as a positive
%   numeric value, caps it against the active parallel pool size (if accessible),
%   and returns a finite non-negative integer suitable for parfor (i = 1:N, parfor_limit).
%   Returns parfor_limit = 0 when running inside a worker or capped to <= 1 worker
%   so parfor executes directly on the client without Processes-pool IPC overhead.
%   Optionally returns active_workers: the number of workers currently available
%   for client-side parallel execution (1 when running inside a worker or without
%   an active parallel pool).
%
% Workflow:
%   1. Detect worker context and active parallel pool size (safe when PCT is absent).
%   2. Apply config.num_workers cap and clamp to a finite non-negative integer for parfor.
%   3. Compute active_workers for downstream worker-aware batch splitting.
%
% Inputs:
%   config         - (struct) Configuration struct optionally containing .num_workers.
%
% Outputs:
%   parfor_limit   - (double) Finite non-negative integer specifying max parallel workers
%                    (0 = run serially on client without worker IPC overhead).
%   active_workers - (double) Effective active worker count for batch splitting (>= 1).
%
% Example:
%   [M, W] = HERA.run.get_parfor_limit(config);
%   parfor (b = 1:num_batches, M)
%
% Author: Lukas von Erdmannsdorff

    arguments
        config (1,1) struct
    end

    % 1. Detect active parallel pool size and worker context (safe without PCT)
    current_pool_size = Inf;
    is_on_worker = false;
    try
        is_on_worker = ~isempty(getCurrentTask());
        if ~is_on_worker
            pool = gcp('nocreate');
            if ~isempty(pool)
                current_pool_size = pool.NumWorkers;
            end
        end
    catch
        % Accessing pool properties (like NumWorkers) is not allowed on workers
        % or without Parallel Computing Toolbox; fall back to Inf so config.num_workers (if set) is still respected.
    end

    % 2. Apply user-configured worker cap if provided
    if isfield(config, 'num_workers') && isnumeric(config.num_workers) && ~isempty(config.num_workers) ...
            && isreal(config.num_workers) && isfinite(config.num_workers(1)) && config.num_workers(1) > 0
        parfor_limit = min(current_pool_size, config.num_workers(1));
    else
        parfor_limit = current_pool_size;
    end

    % 3. Enforce a finite non-negative integer for MATLAB's parfor second argument.
    %    Return 0 when running inside a worker or capped at <= 1 worker so parfor
    %    executes directly on the client without Processes-pool IPC overhead.
    if is_on_worker
        parfor_limit = 0;
    else
        if ~isfinite(parfor_limit)
            % MATLAB parfor rejects Inf and requires a finite non-negative integer; 500 allows auto-pool
            % startup without capping typical desktop/HPC clusters.
            parfor_limit = 500;
        end
        % Clamp via int32 to stay within MATLAB's parfor limit bound while returning uniform double.
        parfor_limit = double(int32(max(0, round(parfor_limit))));
        if parfor_limit <= 1
            parfor_limit = 0;
        end
    end

    % 4. Effective active worker count for worker-aware batch splitting
    % Treat non-finite current_pool_size (no active pool or missing PCT) as 1 so callers do not
    % fragment batches for non-existent workers.
    if is_on_worker || ~isfinite(current_pool_size)
        active_workers = 1;
    else
        active_workers = double(int32(max(1, min(parfor_limit, round(current_pool_size)))));
    end
end
