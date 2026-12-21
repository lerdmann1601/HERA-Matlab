classdef RunExecution
    % RUNEXECUTION - Unit Test Cases for HERA.run Batch Sizing & Memory Heuristics
    %
    % Description:
    %   Provides modular unit tests for memory-aware batch sizing and system RAM
    %   detection in +HERA/+run/get_batch_config.m and +HERA/+run/get_target_memory.m.
    %   Invoked by the master orchestrator +HERA/+test/UnitTests.m.
    %
    % Scope:
    %   - get_batch_config: Single-batch fit, memory splitting, min_batch_size clamping,
    %     worker scaling, default fallbacks, chunk alignment, RAM-safety override, and
    %     worker-aware single-wave batch splitting (target_min_batches)
    %   - get_parfor_limit: Worker cap and active_workers detection
    %   - get_target_memory: Platform execution, lower-bound safety limits, custom overrides
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_batch_fits_memory(testCase)
            % Case: Total memory needed is well within effective memory
            % Expectation: 1 batch, batch_size = num_iterations

            import HERA.run.get_batch_config

            config.system.target_memory = 1000; % 1000 MB
            config.num_workers = 1;

            iterations = 100;
            bytes_per_iter = 1024; % 1 KB per iter -> Total ~0.1 MB

            [batch_size, num_batches] = get_batch_config(config, iterations, bytes_per_iter);

            testCase.verifyEqual(num_batches, int32(1));
            testCase.verifyEqual(batch_size, double(iterations));
        end

        function test_batch_splitting(testCase)
            % Case: Total memory needed exceeds effective memory
            % Expectation: >1 batches, batch_size < iterations

            import HERA.run.get_batch_config

            target_mem = 10; % 10 MB restricted memory
            config.system.target_memory = target_mem;
            config.num_workers = 1;

            % Request ~20 MB total (double the capacity)
            % 20,000 iters * 1024 bytes = ~20 MB
            iterations = 20000;
            bytes_per_iter = 1024;

            [batch_size, num_batches] = get_batch_config(config, iterations, bytes_per_iter);

            testCase.verifyGreaterThan(num_batches, int32(1), 'Should require multiple batches');
            testCase.verifyLessThan(batch_size, double(iterations), 'Batch size should be reduced');

            % Verify calculated batch size roughly fits in 10MB
            % 10 MB * 1024^2 / 1024 bytes = 10,240 items max
            testCase.verifyLessThanOrEqual(batch_size, 10240, 'Batch size exceeds memory limit calculation');
        end

        function test_min_batch_size(testCase)
            % Case: Calculated fit is very small, should respect minimum

            import HERA.run.get_batch_config

            config.system.target_memory = 1; % 1 MB tiny memory
            config.system.min_batch_size = 50;
            config.num_workers = 1;

            % Huge per-iter size to force small batches
            % 100 KB per iter -> 10 iters = 1 MB.
            % 'max_items_fitting' would be ~10.
            bytes_per_iter = 100 * 1024;
            iterations = 100;

            [batch_size, ~] = get_batch_config(config, iterations, bytes_per_iter);

            testCase.verifyEqual(batch_size, double(50), 'Should clamp to min_batch_size even if it exceeds memory target');
        end

        function test_worker_scaling(testCase)
            % Case: More workers reduce effective memory per worker

            import HERA.run.get_batch_config

            config.system.target_memory = 100; % 100 MB total system RAM target

            iterations = 10000;
            bytes_per_iter = 1024; % total 10 MB needed

            % 1 Worker: 100 MB effective > 10 MB needed -> 1 batch
            config.num_workers = 1;
            [~, n_b1] = get_batch_config(config, iterations, bytes_per_iter);

            % 20 Workers: 5 MB effective < 10 MB needed -> splitting needed
            config.num_workers = 20;
            [~, n_b2] = get_batch_config(config, iterations, bytes_per_iter);

            testCase.verifyEqual(n_b1, int32(1));
            testCase.verifyGreaterThan(n_b2, int32(1));
        end

        function test_defaults(testCase)
            % Case: Empty config, should use internal defaults (200MB, 100 min)

            import HERA.run.get_batch_config
            config = struct();

            % Small request should fit
            [bs, nb] = get_batch_config(config, 50, 100);

            testCase.verifyEqual(nb, int32(1));
            testCase.verifyEqual(bs, 50);
        end

        function test_get_target_memory_execution(testCase)
            % Just ensure it runs on the current platform without crashing
            import HERA.run.get_target_memory

            [target, ram, status] = get_target_memory();

            testCase.verifyNotEmpty(target);
            testCase.verifyClass(target, 'double');

            if isnan(ram)
                % If detection failed, check we have a status message
                testCase.verifyNotEmpty(status);
            else
                testCase.verifyGreaterThan(ram, 0);
            end
        end

        function test_target_memory_constraints(testCase)
            % Must always be >= 200 MB
            import HERA.run.get_target_memory

            target = get_target_memory();

            testCase.verifyGreaterThanOrEqual(target, 200);
        end

        function test_batch_chunk_alignment_and_ram_safety(testCase)
            % Case: Chunk-Aligned Batch Sizing and RAM-Safety Override
            % Description: Verifies that get_batch_config aligns batches to rng_chunk_size,
            %              respects max_batch_size, and enforces effective_memory when
            %              respect_ram_over_min_batch is enabled.

            import HERA.run.get_batch_config
            import HERA.run.get_target_memory

            % 1. Chunk alignment and max_batch_size override
            cfg = struct();
            cfg.num_workers = 1;
            cfg.system.target_memory = 100;
            cfg.system.rng_chunk_size = 50;
            cfg.system.max_batch_size = 225;
            [bs, nb, chunk] = get_batch_config(cfg, 1000, 100);
            testCase.verifyEqual(chunk, 50);
            testCase.verifyEqual(bs, 200, 'max_batch_size should align down to multiple of rng_chunk_size');
            testCase.verifyEqual(nb, int32(5));

            % 2. RAM-safe mode caps below min_batch_size when memory budget requires it
            cfg_ram = struct();
            cfg_ram.num_workers = 1;
            cfg_ram.system.target_memory = 1; % 1 MB
            cfg_ram.system.min_batch_size = 100;
            cfg_ram.system.rng_chunk_size = 50;
            cfg_ram.system.respect_ram_over_min_batch = true;
            [bs_ram, ~] = get_batch_config(cfg_ram, 500, 100 * 1024); % ~10 items fit in 1 MB
            testCase.verifyLessThanOrEqual(bs_ram, 10, 'RAM-safe mode must stay within effective_memory');
            testCase.verifyGreaterThanOrEqual(bs_ram, 1);

            % 3. Custom get_target_memory heuristic overrides
            cfg_mem = struct();
            cfg_mem.system.mem_per_gb_ram = 50;
            cfg_mem.system.min_target_memory = 512;
            [target_custom, ~, ~] = get_target_memory(cfg_mem);
            testCase.verifyGreaterThanOrEqual(target_custom, 512);
        end

        function test_worker_aware_batch_splitting_and_parfor_limit(testCase)
            % Case: Worker-aware single-wave splitting (target_min_batches) and get_parfor_limit
            import HERA.run.get_batch_config
            import HERA.run.get_parfor_limit

            cfg = struct();
            cfg.num_workers = 8;
            cfg.system.target_memory = 1000;
            cfg.system.rng_chunk_size = 50;

            % 1. Exact worker multiple: 4000 / 8 = 500 (10 chunks each, 8 batches in 1 wave)
            [bs_4k, nb_4k, chunk_4k] = get_batch_config(cfg, 4000, 1024, 8);
            testCase.verifyEqual(chunk_4k, 50);
            testCase.verifyEqual(bs_4k, 500);
            testCase.verifyEqual(nb_4k, int32(8));

            % 2. Non-divisible chunks: 1000 -> 20 chunks / 8 workers -> ceil(20/8)*50 = 150 (7 batches in 1 wave)
            [bs_1k, nb_1k] = get_batch_config(cfg, 1000, 1024, 8);
            testCase.verifyEqual(bs_1k, 150);
            testCase.verifyEqual(nb_1k, int32(7));

            % 3. Small workload (B <= rng_chunk_size) stays a single batch
            [bs_small, nb_small] = get_batch_config(cfg, 40, 1024, 8);
            testCase.verifyEqual(bs_small, 40);
            testCase.verifyEqual(nb_small, int32(1));

            % 4. Never increases batch_size beyond RAM-safe limit
            cfg_tight = cfg;
            cfg_tight.system.target_memory = 1; % Very tight RAM forces small batches
            cfg_tight.system.min_batch_size = 50;
            [bs_ram_only, ~] = get_batch_config(cfg_tight, 4000, 10 * 1024);
            [bs_ram_split, ~] = get_batch_config(cfg_tight, 4000, 10 * 1024, 8);
            testCase.verifyLessThanOrEqual(bs_ram_split, bs_ram_only, ...
                'Worker-aware splitting must never exceed the RAM-safe batch size');

            % 5. get_parfor_limit 2-output API respects explicit cap and bounds active_workers
            cfg_one = struct('num_workers', 1);
            [lim1, act1] = get_parfor_limit(cfg_one);
            testCase.verifyEqual(lim1, 1);
            testCase.verifyEqual(act1, 1);

            cfg_cap = struct('num_workers', 2);
            [lim2, act2] = get_parfor_limit(cfg_cap);
            testCase.verifyLessThanOrEqual(lim2, 2);
            testCase.verifyGreaterThanOrEqual(act2, 1);
            testCase.verifyLessThanOrEqual(act2, lim2);
        end

    end
end
