function [batch_size, num_batches, rng_chunk_size] = get_batch_config(config, num_iterations, bytes_per_iteration, target_min_batches)
% GET_BATCH_CONFIG - Calculates optimal batch sizes for parallel processing.
%
% Syntax:
%   [batch_size, num_batches] = HERA.run.get_batch_config(config, num_iterations, bytes_per_iteration)
%   [batch_size, num_batches, rng_chunk_size] = HERA.run.get_batch_config(config, num_iterations, bytes_per_iteration)
%   [batch_size, num_batches, rng_chunk_size] = HERA.run.get_batch_config(config, num_iterations, bytes_per_iteration, target_min_batches)
%
% Description:
%   Calculates the optimal batch configuration for parallel processing to ensure
%   memory stability and hardware-independent reproducibility. Dynamically adjusts
%   physical RAM batch sizes based on available system resources and estimated memory
%   footprint per iteration, while aligning batch boundaries to the configured logical
%   RNG chunk size ('rng_chunk_size') so downstream chunked RNG avoids wasted draws.
%   When target_min_batches > 1 is provided (e.g., for outer parfor loops over batches),
%   batch_size is additionally capped downward to a chunk-aligned multiple so all
%   active workers can run in a single balanced parallel wave without exceeding RAM.
%
% Workflow:
%   1. System Configuration:
%      Retrieves memory limits ('target_memory'), batch constraints ('min_batch_size',
%      'max_batch_size', 'respect_ram_over_min_batch'), and logical RNG chunking
%      ('rng_chunk_size') from the config struct.
%   2. Resource Detection:
%      Determines the available worker count (via config or feature detection)
%      to calculate the effective memory available per worker.
%   3. Safety Limit Calculation:
%      Estimates the total memory requirement for the requested iterations.
%   4. Batch Sizing & Chunk Alignment:
%      - If Total Memory <= Effective Memory: Takes all items (capped by max_batch_size).
%      - If Total Memory > Effective Memory: Splits iterations into RAM-safe batches
%        aligned to multiples of rng_chunk_size.
%      - If target_min_batches > 1: Caps batch_size downward to chunk-aligned slices
%        across target_min_batches workers (single-wave makespan minimization).
%   5. Final Validation:
%      Applies defensive checks (NaN/Inf/positive bounds) to guarantee valid
%      scalar outputs for downstream parallel loops.
%
% Inputs:
%   config              - (struct) Configuration struct optionally containing:
%                           .system.target_memory              (default: 200 MB)
%                           .system.min_batch_size             (default: 100)
%                           .system.max_batch_size             (default: 50000)
%                           .system.rng_chunk_size             (default: 50)
%                           .system.respect_ram_over_min_batch (default: false if omitted)
%                           .num_workers                       (optional)
%   num_iterations      - (double) Total number of iterations/samples to process (e.g., B).
%   bytes_per_iteration - (double) Estimated memory usage per single iteration in bytes.
%   target_min_batches  - (double, optional) Desired parallel worker split count (>= 1, default: 1).
%                         Used by outer parfor-over-batches loops to saturate available workers
%                         with chunk-aligned single-wave batches.
%
% Outputs:
%   batch_size          - (double) Number of iterations to process in one physical batch.
%   num_batches         - (int32)  Total number of batches required.
%   rng_chunk_size      - (double) Active logical RNG chunk size for draw_chunked_indices.
%
% Example:
%   [b_size, n_batches, chunk] = HERA.run.get_batch_config(cfg, 1000, 800);
%
% Author: Lukas von Erdmannsdorff

    arguments
        config (1,1) struct
        num_iterations (1,1) double
        bytes_per_iteration (1,1) double
        target_min_batches (1,1) double {mustBeFinite, mustBePositive, mustBeInteger} = 1
    end

    % 1. Resolve customizable system heuristics with defensive fallbacks
    %    Target memory: Maximum RAM to consume across active worker slots (default: 200 MB).
    target_memory = 200;
    min_batch_size = 100;
    max_batch_size = 50000;
    rng_chunk_size = 50;
    respect_ram_over_min_batch = false;

    if isfield(config, 'system') && isstruct(config.system)
        sys = config.system;
        if isfield(sys, 'target_memory') && ~isempty(sys.target_memory) ...
                && isnumeric(sys.target_memory) && isfinite(sys.target_memory(1)) && sys.target_memory(1) > 0
            target_memory = double(sys.target_memory(1));
        end
        if isfield(sys, 'min_batch_size') && ~isempty(sys.min_batch_size) ...
                && isnumeric(sys.min_batch_size) && isfinite(sys.min_batch_size(1)) && sys.min_batch_size(1) >= 1
            min_batch_size = round(double(sys.min_batch_size(1)));
        end
        if isfield(sys, 'max_batch_size') && ~isempty(sys.max_batch_size) ...
                && isnumeric(sys.max_batch_size) && isfinite(sys.max_batch_size(1)) && sys.max_batch_size(1) >= 1
            max_batch_size = round(double(sys.max_batch_size(1)));
        end
        if isfield(sys, 'rng_chunk_size') && ~isempty(sys.rng_chunk_size) ...
                && isnumeric(sys.rng_chunk_size) && isfinite(sys.rng_chunk_size(1)) && sys.rng_chunk_size(1) >= 1
            rng_chunk_size = round(double(sys.rng_chunk_size(1)));
        end
        if isfield(sys, 'respect_ram_over_min_batch') && ~isempty(sys.respect_ram_over_min_batch) ...
                && (islogical(sys.respect_ram_over_min_batch) || isnumeric(sys.respect_ram_over_min_batch)) ...
                && isreal(sys.respect_ram_over_min_batch) && isfinite(sys.respect_ram_over_min_batch(1))
            respect_ram_over_min_batch = logical(sys.respect_ram_over_min_batch(1));
        end
    end
    % Guarantee min_batch_size never exceeds max_batch_size when a small cap is configured.
    min_batch_size = min(min_batch_size, max_batch_size);

    % 2. Determine Number of Workers
    %    Used to scale effective memory down (assuming parallel workers share system RAM).
    if isfield(config, 'num_workers') && isnumeric(config.num_workers) && ~isempty(config.num_workers) ...
            && isfinite(config.num_workers(1)) && config.num_workers(1) > 0
        num_workers = double(config.num_workers(1));
    else
        % Robust feature detection for core count
        num_workers = feature('numcores');
    end
    
    % Safety: Ensure at least 1 worker to avoid division by zero
    num_workers = max(1, num_workers);

    % 3. Calculate Effective Memory per Worker
    %    Accounts for the fact that parallel workers share system RAM.
    effective_memory = target_memory / num_workers;

    % 4. Estimate Total Memory Needed
    %    How much RAM would satisfying the full request take?
    % Guard against <= 0 byte estimates so max_items_fitting never divides by zero or yields Inf.
    safe_bytes = max(1, double(bytes_per_iteration));
    total_memory_needed = (double(num_iterations) * safe_bytes) / (1024^2); % in MB

    % 5. Determine Physical Batch Size (Aligned to Logical RNG Chunks when Split)
    if total_memory_needed <= double(effective_memory)
        if double(num_iterations) <= max_batch_size
            % Single-batch pass never splits across chunk boundaries, so chunk alignment is unnecessary.
            batch_size = double(num_iterations);
        else
            % Align multi-batch splits to rng_chunk_size to avoid redundant partial-chunk RNG draws.
            batch_size = align_to_chunk(max_batch_size, rng_chunk_size, 1);
        end
    else
        max_items_fitting = floor((double(effective_memory) * 1024^2) / safe_bytes);

        if respect_ram_over_min_batch && max_items_fitting < min_batch_size
            % RAM-safe mode: Stay within effective_memory rather than forcing min_batch_size
            capped_fit = max(1, min(max_items_fitting, max_batch_size));
            batch_size = align_to_chunk(capped_fit, rng_chunk_size, 1);
        else
            % Standard mode: Constrain between min_batch_size and max_batch_size
            raw_batch = max(min_batch_size, min(max_items_fitting, max_batch_size));
            batch_size = align_to_chunk(raw_batch, rng_chunk_size, min_batch_size);
        end
    end

    % 5b. Worker-Aware Single-Wave Splitting (Optional, for outer parfor-over-batches loops)
    %     Caps batch_size downward to a clean multiple of rng_chunk_size so active workers
    %     execute in one balanced parallel wave without ever exceeding the RAM-safe limit.
    % Splitting a job smaller than one RNG chunk breaks chunk alignment and adds IPC overhead exceeding compute gain.
    if target_min_batches > 1 && num_iterations > rng_chunk_size
        total_chunks = ceil(double(num_iterations) / rng_chunk_size);
        chunks_per_worker = max(1, ceil(total_chunks / target_min_batches));
        worker_batch_size = chunks_per_worker * rng_chunk_size;
        if worker_batch_size < batch_size
            batch_size = worker_batch_size;
        end
    end

    % 6. Calculate Number of Batches
    calc_num_batches = double(ceil(double(num_iterations) / batch_size));

    % 7. Final Safety Checks (Defense against Inf/NaN/non-positive values)
    if isempty(calc_num_batches) || isnan(calc_num_batches) || isinf(calc_num_batches) || calc_num_batches < 1
        calc_num_batches = 1;
        batch_size = max(1, double(num_iterations)); % Fallback: process all at once if logic fails
    end

    % Cast to standard types for output
    num_batches = int32(round(calc_num_batches));
    batch_size = double(batch_size);
    rng_chunk_size = double(rng_chunk_size);
end

function out_val = align_to_chunk(val, chunk_sz, min_val)
% ALIGN_TO_CHUNK - Floors val to a multiple of chunk_sz while staying >= min_val.
% Floors downward so batch_size never exceeds the RAM budget; leaves val unchanged if flooring drops below min_val.
%
% Inputs:
%   val      - (double) Candidate batch size before chunk alignment.
%   chunk_sz - (double) RNG chunk size to align downward to.
%   min_val  - (double) Lower bound; flooring is skipped if it would fall below min_val.
%
% Outputs:
%   out_val  - (double) Chunk-aligned batch size or original val.
    out_val = val;
    if val >= chunk_sz
        aligned = floor(val / chunk_sz) * chunk_sz;
        if aligned >= min_val
            out_val = aligned;
        end
    end
end
