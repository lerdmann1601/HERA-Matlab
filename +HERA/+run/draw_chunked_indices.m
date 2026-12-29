function indices = draw_chunked_indices(s_stream, base_offset, n_rows, start_col, batch_len, rng_chunk_size)
% DRAW_CHUNKED_INDICES - Generates hardware-independent bootstrap index matrices via logical RNG chunks.
%
% Syntax:
%   indices = HERA.run.draw_chunked_indices(s_stream, base_offset, n_rows, start_col, batch_len, rng_chunk_size)
%
% Description:
%   Decouples logical RNG substream assignment from physical RAM batch sizing.
%   Every bootstrap column k in [1, B] is deterministically mapped to a fixed logical
%   chunk c = floor((k - 1) / rng_chunk_size) + 1 and substream (base_offset + c).
%   As a result, any physical batch_size (whether single-batch on a workstation or
%   multi-batch on a memory-constrained laptop/container) produces bit-identical
%   int32 resampling index matrices column for column.
%
% Workflow:
%   1. Determine the logical chunk range [c_first, c_last] overlapping [start_col, end_col].
%   2. For each overlapping chunk c, position a local copy of s_stream at Substream = base_offset + c.
%   3. Generate column-major int32 indices for the required slice and write them into the
%      pre-allocated output matrix without dynamic reallocation.
%
% Inputs:
%   s_stream       - (RandStream) Substream-capable random stream (e.g., 'mlfg6331_64').
%   base_offset    - (double) Non-negative integer substream base offset for this stage/metric.
%   n_rows         - (double) Number of observations (rows) to resample per column.
%   start_col      - (double) 1-based global index of the first bootstrap column in this batch.
%   batch_len      - (double) Number of bootstrap columns in this physical batch.
%   rng_chunk_size - (double) Fixed logical chunk size (default: 50).
%
% Outputs:
%   indices        - (int32) [n_rows x batch_len] matrix of bootstrap resampling indices in [1, n_rows].
%
% Example:
%   s = RandStream('mlfg6331_64', 'Seed', 123);
%   idx = HERA.run.draw_chunked_indices(s, 1000, 30, 1, 100, 50);
%
% Author: Lukas von Erdmannsdorff

    arguments
        s_stream
        base_offset (1,1) double {mustBeFinite, mustBeNonnegative, mustBeInteger}
        n_rows (1,1) double {mustBeFinite, mustBePositive, mustBeInteger}
        start_col (1,1) double {mustBeFinite, mustBePositive, mustBeInteger}
        batch_len (1,1) double {mustBeFinite, mustBeNonnegative, mustBeInteger}
        rng_chunk_size (1,1) double {mustBeFinite, mustBePositive, mustBeInteger} = 50
    end

    % 1. Handle empty batch request cleanly
    if batch_len == 0
        indices = zeros(n_rows, 0, 'int32');
        return;
    end

    % 2. Pre-allocate output buffer and compute overlapping logical chunk bounds
    indices = zeros(n_rows, batch_len, 'int32');
    end_col = start_col + batch_len - 1;
    c_first = floor((start_col - 1) / rng_chunk_size) + 1;
    c_last  = floor((end_col - 1) / rng_chunk_size) + 1;

    % 3. Fill output columns deterministically from each logical chunk's substream
    % Note: RandStream is a MATLAB handle class, so s_local aliases s_stream rather than deep-copying;
    % determinism holds because every chunk explicitly sets Substream = base_offset + c before drawing
    % (and parfor workers receive independent deserialized stream instances).
    s_local = s_stream;
    out_pos = 1;
    for c = c_first:c_last
        chunk_global_start = (c - 1) * rng_chunk_size + 1;
        chunk_global_end   = c * rng_chunk_size;

        % Intersect logical chunk with requested batch column range
        ov_start = max(start_col, chunk_global_start);
        ov_end   = min(end_col, chunk_global_end);
        local_start = ov_start - chunk_global_start + 1;
        local_end   = ov_end - chunk_global_start + 1;
        n_take      = ov_end - ov_start + 1;

        s_local.Substream = base_offset + c;

        % Column-major generation guarantees bit-identical slices even for partial chunks
        % Drawing up to local_end skips unused tail columns; when local_start > 1, columns
        % 1:(local_start - 1) must still be drawn and discarded to advance the PRNG to local_start.
        if local_start == 1
            indices(:, out_pos:(out_pos + n_take - 1)) = randi(s_local, n_rows, [n_rows, local_end], 'int32');
        else
            chunk_block = randi(s_local, n_rows, [n_rows, local_end], 'int32');
            indices(:, out_pos:(out_pos + n_take - 1)) = chunk_block(:, local_start:local_end);
        end

        out_pos = out_pos + n_take;
    end
end
