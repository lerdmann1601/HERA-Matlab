classdef RunExecution
    % RUNEXECUTION - Unit Test Cases for HERA.run Setup, Batching, Thresholds & CLI Dispatch
    %
    % Description:
    %   Provides modular unit tests for memory-aware batch sizing, system RAM detection,
    %   worker limits, fixed-threshold resolution, setup_environment fail-fast guards,
    %   and non-interactive start_ranking dispatch contracts.
    %   Invoked by the master orchestrator +HERA/+test/UnitTests.m.
    %
    % Scope:
    %   - get_batch_config: Fit, splitting, min/max clamping, worker scaling, chunk alignment & RAM safety
    %   - get_parfor_limit & worker-aware single-wave batch splitting
    %   - get_target_memory: Platform execution, lower bound, and custom heuristic overrides
    %   - resolve_fixed_thresholds: Scalar/vector/JSON-null cell parsing and fail-fast validation
    %   - setup_environment: Fail-fast input guards and shuffled RNG initialization
    %   - start_ranking: Non-interactive CLI error guards and direct struct dispatch
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_batch_config_memory_splitting_and_clamping(testCase)
            % Case: Batch Fitting, Memory Splitting, Clamping, Worker Scaling & Chunk Alignment
            import HERA.run.get_batch_config

            % 1. Single-batch fit & empty-config defaults
            cfg_fit = struct('num_workers', 1, 'system', struct('target_memory', 1000));
            [bs, nb] = get_batch_config(cfg_fit, 100, 1024);
            testCase.verifyEqual(nb, int32(1));
            testCase.verifyEqual(bs, 100);

            [bs_def, nb_def] = get_batch_config(struct(), 50, 100);
            testCase.verifyEqual(nb_def, int32(1));
            testCase.verifyEqual(bs_def, 50);

            % 2. Memory splitting when exceeding budget (~20 MB vs 10 MB limit)
            cfg_split = struct('num_workers', 1, 'system', struct('target_memory', 10));
            [bs_sp, nb_sp] = get_batch_config(cfg_split, 20000, 1024);
            testCase.verifyGreaterThan(nb_sp, int32(1), 'Should require multiple batches');
            testCase.verifyLessThan(bs_sp, 20000);
            testCase.verifyLessThanOrEqual(bs_sp, 10240, 'Batch size must stay within memory limit');

            % 3. min_batch_size clamping (when respect_ram_over_min_batch is off)
            cfg_min = struct('num_workers', 1, 'system', struct('target_memory', 1, 'min_batch_size', 50));
            [bs_min, ~] = get_batch_config(cfg_min, 100, 100 * 1024);
            testCase.verifyEqual(bs_min, 50, 'Should clamp to min_batch_size');

            % 4. Worker scaling reduces effective memory per worker
            cfg_w = struct('num_workers', 1, 'system', struct('target_memory', 100));
            [~, n_b1] = get_batch_config(cfg_w, 10000, 1024);
            cfg_w.num_workers = 20;
            [~, n_b2] = get_batch_config(cfg_w, 10000, 1024);
            testCase.verifyEqual(n_b1, int32(1));
            testCase.verifyGreaterThan(n_b2, int32(1));

            % 5. Chunk alignment, max_batch_size override & RAM-safe cap
            cfg_ch = struct('num_workers', 1, 'system', struct( ...
                'target_memory', 100, 'rng_chunk_size', 50, 'max_batch_size', 225));
            [bs_ch, nb_ch, chunk] = get_batch_config(cfg_ch, 1000, 100);
            testCase.verifyEqual(chunk, 50);
            testCase.verifyEqual(bs_ch, 200, 'max_batch_size should align down to multiple of rng_chunk_size');
            testCase.verifyEqual(nb_ch, int32(5));

            cfg_ram = struct('num_workers', 1, 'system', struct( ...
                'target_memory', 1, 'min_batch_size', 100, 'rng_chunk_size', 50, ...
                'respect_ram_over_min_batch', true));
            [bs_ram, ~] = get_batch_config(cfg_ram, 500, 100 * 1024);
            testCase.verifyLessThanOrEqual(bs_ram, 10, 'RAM-safe mode must stay within effective_memory');
            testCase.verifyGreaterThanOrEqual(bs_ram, 1);

            % NaN respect_ram_over_min_batch and min_batch_size > max_batch_size safety
            cfg_nan = struct('num_workers', 1, 'system', struct( ...
                'target_memory', 1, 'min_batch_size', 100, 'max_batch_size', 40, ...
                'respect_ram_over_min_batch', NaN));
            [bs_cap, ~] = get_batch_config(cfg_nan, 500, 100 * 1024);
            testCase.verifyLessThanOrEqual(bs_cap, 40, 'batch_size must never exceed max_batch_size');
        end

        function test_worker_aware_splitting_and_parfor_limit(testCase)
            % Case: Worker-aware single-wave splitting (target_min_batches) and get_parfor_limit
            import HERA.run.get_batch_config
            import HERA.run.get_parfor_limit

            cfg = struct('num_workers', 8, 'system', struct('target_memory', 1000, 'rng_chunk_size', 50));

            % Exact worker multiple: 4000 / 8 = 500 (8 batches in 1 wave)
            [bs_4k, nb_4k, chunk_4k] = get_batch_config(cfg, 4000, 1024, 8);
            testCase.verifyEqual(chunk_4k, 50);
            testCase.verifyEqual(bs_4k, 500);
            testCase.verifyEqual(nb_4k, int32(8));

            % Non-divisible chunks: 1000 -> ceil(20/8)*50 = 150 (7 batches in 1 wave)
            [bs_1k, nb_1k] = get_batch_config(cfg, 1000, 1024, 8);
            testCase.verifyEqual(bs_1k, 150);
            testCase.verifyEqual(nb_1k, int32(7));

            % Small workload (B <= rng_chunk_size) stays a single batch
            [bs_small, nb_small] = get_batch_config(cfg, 40, 1024, 8);
            testCase.verifyEqual(bs_small, 40);
            testCase.verifyEqual(nb_small, int32(1));

            % Never increases batch_size beyond RAM-safe limit
            cfg_tight = cfg;
            cfg_tight.system.target_memory = 1;
            cfg_tight.system.min_batch_size = 50;
            [bs_ram_only, ~] = get_batch_config(cfg_tight, 4000, 10 * 1024);
            [bs_ram_split, ~] = get_batch_config(cfg_tight, 4000, 10 * 1024, 8);
            testCase.verifyLessThanOrEqual(bs_ram_split, bs_ram_only, ...
                'Worker-aware splitting must never exceed the RAM-safe batch size');

            % get_parfor_limit returns 0 (client serial, no IPC) for <=1 worker and bounds active_workers
            [lim1, act1] = get_parfor_limit(struct('num_workers', 1));
            testCase.verifyEqual(lim1, 0);
            testCase.verifyEqual(act1, 1);

            [lim2, act2] = get_parfor_limit(struct('num_workers', 2));
            testCase.verifyLessThanOrEqual(lim2, 2);
            testCase.verifyGreaterThanOrEqual(act2, 1);
            if lim2 == 0
                testCase.verifyEqual(act2, 1);
            else
                testCase.verifyLessThanOrEqual(act2, lim2);
            end
        end

        function test_get_target_memory_bounds_and_overrides(testCase)
            % Case: System RAM Detection, Safety Floor & Custom Overrides
            import HERA.run.get_target_memory

            [target, ram, status] = get_target_memory();
            testCase.verifyNotEmpty(target);
            testCase.verifyClass(target, 'double');
            testCase.verifyGreaterThanOrEqual(target, 200);
            if isnan(ram)
                testCase.verifyNotEmpty(status);
            else
                testCase.verifyGreaterThan(ram, 0);
            end

            cfg_mem = struct('system', struct('mem_per_gb_ram', 50, 'min_target_memory', 512));
            [target_custom, ~, ~] = get_target_memory(cfg_mem);
            testCase.verifyGreaterThanOrEqual(target_custom, 512);
        end

        function test_resolve_fixed_thresholds(testCase)
            % Case: Fixed/Mixed Threshold Resolution, JSON-Null Cell Decoding & Domain Validation
            import HERA.run.resolve_fixed_thresholds

            [lang, ~] = HERA.test.TestHelper.get_test_resources();

            % 1. Empty / default -> all dynamic
            spec_def = resolve_fixed_thresholds(struct(), 3, lang);
            testCase.verifyFalse(spec_def.any_fixed);
            testCase.verifyFalse(spec_def.all_fixed);
            testCase.verifyTrue(spec_def.any_dynamic);
            testCase.verifyFalse(spec_def.fixed_rel_sem_cap);
            testCase.verifyTrue(all(isnan(spec_def.fixed_d)));
            testCase.verifyTrue(all(isnan(spec_def.fixed_rel)));

            % 2. Scalar broadcast & full fixed
            cfg_all = struct('fixed_d_thresh', 0.25, 'fixed_rel_thresh', 0.05, 'fixed_rel_sem_cap', true);
            spec_all = resolve_fixed_thresholds(cfg_all, 2, lang);
            testCase.verifyTrue(spec_all.all_fixed);
            testCase.verifyFalse(spec_all.any_dynamic);
            testCase.verifyTrue(spec_all.fixed_rel_sem_cap);
            testCase.verifyEqual(spec_all.fixed_d, [0.25, 0.25]);
            testCase.verifyEqual(spec_all.fixed_rel, [0.05, 0.05]);

            % 3. Mixed JSON-decoded cell array with null -> NaN (dynamic)
            decoded = jsondecode('{"fixed_d_thresh":[0.2, null, 0.15],"fixed_rel_thresh":[null, 0.05, null]}');
            spec_mix = resolve_fixed_thresholds(decoded, 3, lang);
            testCase.verifyTrue(spec_mix.any_fixed);
            testCase.verifyTrue(spec_mix.any_dynamic);
            testCase.verifyFalse(spec_mix.all_fixed);
            testCase.verifyEqual(spec_mix.is_fixed_d, [true, false, true]);
            testCase.verifyEqual(spec_mix.is_fixed_rel, [false, true, false]);
            testCase.verifyEqual(spec_mix.fixed_d([1, 3]), [0.2, 0.15]);
            testCase.verifyTrue(isnan(spec_mix.fixed_d(2)));
            testCase.verifyEqual(spec_mix.fixed_rel(2), 0.05);

            % 4. Fail-fast domain & shape validation
            testCase.verifyError(@() resolve_fixed_thresholds(struct('fixed_d_thresh', 1.2), 2, lang), 'HERA:InvalidThreshold');
            testCase.verifyError(@() resolve_fixed_thresholds(struct('fixed_d_thresh', -0.1), 2, lang), 'HERA:InvalidThreshold');
            testCase.verifyError(@() resolve_fixed_thresholds(struct('fixed_rel_thresh', -0.01), 2, lang), 'HERA:InvalidThreshold');
            testCase.verifyError(@() resolve_fixed_thresholds(struct('fixed_rel_thresh', Inf), 2, lang), 'HERA:InvalidThreshold');
            testCase.verifyError(@() resolve_fixed_thresholds(struct('fixed_d_thresh', [0.1, 0.2]), 3, lang), 'HERA:InvalidThreshold');
            testCase.verifyError(@() resolve_fixed_thresholds(struct('fixed_rel_sem_cap', 'yes'), 2, lang), 'HERA:InvalidThreshold');
            testCase.verifyError(@() resolve_fixed_thresholds(struct('fixed_rel_sem_cap', complex(1, 0)), 2, lang), 'HERA:InvalidThreshold');
            spec_miss = resolve_fixed_thresholds(struct('fixed_d_thresh', string(missing)), 2, lang);
            testCase.verifyTrue(all(isnan(spec_miss.fixed_d)));
            spec_str_arr = resolve_fixed_thresholds(struct('fixed_d_thresh', ["0.2", missing]), 2, lang);
            testCase.verifyEqual(spec_str_arr.fixed_d(1), 0.2, 'AbsTol', 1e-12);
            testCase.verifyTrue(isnan(spec_str_arr.fixed_d(2)));
        end

        function test_setup_environment_guards_and_shuffle_rng(testCase)
            % Case: setup_environment Fail-Fast Input Guards & Shuffled Stage Streams
            % Description: Verifies missing data source, missing metric_names, and >3 metric
            %              errors fail fast, and reproducible=false creates isolated stage streams.

            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tmp_dir = fixture.Folder;

            testCase.verifyError(@() HERA.run.setup_environment(struct('metric_names', {{'M1'}})), ...
                'HERA:InvalidInput');
            testCase.verifyError(@() HERA.run.setup_environment(struct('custom_data', {{rand(5, 2)}})), ...
                'HERA:Setup:MissingMetricNames');
            testCase.verifyError(@() HERA.run.setup_environment(struct( ...
                'custom_data', {{rand(5, 2), rand(5, 2), rand(5, 2), rand(5, 2)}}, ...
                'metric_names', {{'M1', 'M2', 'M3', 'M4'}})), ...
                'HERA:InvalidInput');
            testCase.verifyError(@() HERA.run.setup_environment(struct( ...
                'custom_data', {{rand(5, 2)}}, 'metric_names', 'AUC', 'output_dir', tmp_dir)), ...
                'HERA:Setup:MissingMetricNames');
            testCase.verifyError(@() HERA.run.setup_environment(struct( ...
                'custom_data', {{rand(5, 2)}}, 'metric_names', {{'M1'}}, 'num_workers', 0, 'output_dir', tmp_dir)), ...
                'HERA:Setup:InvalidWorkers');
            testCase.verifyError(@() HERA.run.setup_environment(struct( ...
                'custom_data', {{rand(5, 2)}}, 'metric_names', {{'M1'}}, 'create_reports', 'maybe', 'output_dir', tmp_dir)), ...
                'HERA:InvalidInput');
            % Fail-fast validation of alphas, ci_level, seed, and duplicate/non-positive selected_permutations
            testCase.verifyError(@() HERA.run.setup_environment(struct( ...
                'custom_data', {{rand(5, 2)}}, 'metric_names', {{'M1'}}, 'alphas', '0.05%', 'output_dir', tmp_dir)), ...
                'HERA:InvalidInput');
            testCase.verifyError(@() HERA.run.setup_environment(struct( ...
                'custom_data', {{rand(5, 2), rand(5, 2), rand(5, 2)}}, 'metric_names', {{'M1', 'M2', 'M3'}}, ...
                'alphas', [0.01, 0.05], 'output_dir', tmp_dir)), ...
                'HERA:InvalidInput');
            testCase.verifyError(@() HERA.run.setup_environment(struct( ...
                'custom_data', {{rand(5, 2)}}, 'metric_names', {{'M1'}}, 'ci_level', 95, 'output_dir', tmp_dir)), ...
                'HERA:InvalidInput');
            testCase.verifyError(@() HERA.run.setup_environment(struct( ...
                'custom_data', {{rand(5, 2)}}, 'metric_names', {{'M1'}}, 'reproducible', true, 'seed', 1.5, 'output_dir', tmp_dir)), ...
                'HERA:InvalidInput');
            testCase.verifyError(@() HERA.run.setup_environment(struct( ...
                'custom_data', {{rand(5, 2), rand(5, 2)}}, 'metric_names', {{'M1', 'M2'}}, 'ranking_mode', 'M1_M2', ...
                'run_sensitivity_analysis', true, 'selected_permutations', [1, 2; 1, 2], 'output_dir', tmp_dir)), ...
                'HERA:Setup:InvalidPermutations');
            testCase.verifyError(@() HERA.run.setup_environment(struct( ...
                'custom_data', {{rand(5, 2), rand(5, 2)}}, 'metric_names', {{'M1', 'M2'}}, 'ranking_mode', 'M1_M2', ...
                'run_sensitivity_analysis', true, 'selected_permutations', [0, -1], 'output_dir', tmp_dir)), ...
                'HERA:Setup:InvalidPermutations');
            % Fail-fast validation of plot_theme, power_simulations, manual_B_*, and bootstrap_* grids
            testCase.verifyError(@() HERA.run.setup_environment(struct( ...
                'custom_data', {{rand(5, 2)}}, 'metric_names', {{'M1'}}, 'plot_theme', 123, 'output_dir', tmp_dir)), ...
                'HERA:InvalidInput');
            testCase.verifyError(@() HERA.run.setup_environment(struct( ...
                'custom_data', {{rand(5, 2)}}, 'metric_names', {{'M1'}}, 'plot_theme', '   ', 'output_dir', tmp_dir)), ...
                'HERA:InvalidInput');
            testCase.verifyError(@() HERA.run.setup_environment(struct( ...
                'custom_data', {{rand(5, 2)}}, 'metric_names', {{'M1'}}, 'run_power_analysis', true, ...
                'power_simulations', 10.5, 'output_dir', tmp_dir)), ...
                'HERA:PowerAnalysis:InvalidSimulations');
            testCase.verifyError(@() HERA.run.setup_environment(struct( ...
                'custom_data', {{rand(5, 2)}}, 'metric_names', {{'M1'}}, 'manual_B_rank', 0, 'output_dir', tmp_dir)), ...
                'HERA:BootstrapRanking:InvalidManualB');
            testCase.verifyError(@() HERA.run.setup_environment(struct( ...
                'custom_data', {{rand(5, 2)}}, 'metric_names', {{'M1'}}, ...
                'bootstrap_ci', struct('B_start', 0), 'output_dir', tmp_dir)), ...
                'HERA:BCa:InvalidBootstrapGrid');

            % Shuffled RNG initialization (preserve outer diary and global stream)
            origLog = get(0, 'DiaryFile');
            origState = get(0, 'Diary');
            origStream = RandStream.getGlobalStream();
            restoreGuard = onCleanup(@() restore_env_state(origState, origLog, origStream));

            ui = struct( ...
                'custom_data', {{rand(8, 3)}}, ...
                'metric_names', {{'M1'}}, ...
                'output_dir', tmp_dir, ...
                'language', '', ...
                'create_reports', 'false', ...
                'quiet_mode', [], ...
                'create_csvs', [], ...
                'non_interactive', [], ...
                'check_updates', false, ...
                'reproducible', false, ...
                'num_workers', 'auto');
            [ui_out, sd] = HERA.test.TestHelper.runQuietPreserveDiary(@() HERA.run.setup_environment(ui));
            if isfield(sd, 'diary_cleanup')
                sd = rmfield(sd, 'diary_cleanup');
            end
            testCase.verifyTrue(RandStream.getGlobalStream() == sd.s, ...
                'setup_environment must keep configured RandStream active until setupData.stream_cleanup is released');
            testCase.verifyFalse(isfield(ui_out, 'quiet_mode') || isfield(ui_out, 'create_csvs') || isfield(ui_out, 'non_interactive'), ...
                'Empty optional boolean sentinels must be stripped to prevent downstream logical && errors');
            sd = rmfield(sd, 'stream_cleanup');
            testCase.verifyTrue(RandStream.getGlobalStream() == origStream, ...
                'Releasing setupData.stream_cleanup must restore original global RandStream');
            testCase.verifyFalse(ui_out.create_reports, 'String "false" must parse to logical false');
            testCase.verifyEqual(ui_out.ranking_mode, 'M1');
            testCase.verifyTrue(isstruct(sd.stage_streams));
            testCase.verifyTrue(all(isfield(sd.stage_streams, {'thresholds', 'bca', 'ranks', 'power'})));
            testCase.verifyTrue(isfolder(sd.csv_dir));

            % Verify JSON 1D-array column-vector round-trip for selected_permutations ([2; 1] -> [2, 1] / [1, 2])
            ui_perm_off = struct('custom_data', {{rand(8, 3), rand(8, 3)}}, 'metric_names', {{'M1', 'M2'}}, ...
                'ranking_mode', 'M1_M2', 'run_sensitivity_analysis', false, 'selected_permutations', [2; 1], ...
                'output_dir', tmp_dir, 'create_reports', false, 'quiet_mode', true, 'check_updates', false, 'num_workers', 'auto');
            [ui_poff, sd_poff] = HERA.test.TestHelper.runQuietPreserveDiary(@() HERA.run.setup_environment(ui_perm_off));
            if isfield(sd_poff, 'diary_cleanup'), sd_poff = rmfield(sd_poff, 'diary_cleanup'); end
            testCase.verifyTrue(isfolder(sd_poff.csv_dir));
            testCase.verifyEqual(ui_poff.selected_permutations, [1, 2]);
            ui_perm_on = ui_perm_off; ui_perm_on.run_sensitivity_analysis = true;
            [ui_pon, sd_pon] = HERA.test.TestHelper.runQuietPreserveDiary(@() HERA.run.setup_environment(ui_perm_on));
            if isfield(sd_pon, 'diary_cleanup'), sd_pon = rmfield(sd_pon, 'diary_cleanup'); end
            testCase.verifyTrue(isfolder(sd_pon.csv_dir));
            testCase.verifyEqual(ui_pon.selected_permutations, [2, 1]);
            clear restoreGuard;
        end

        function test_start_ranking_noninteractive_dispatch_and_guards(testCase)
            % Case: Non-Interactive start_ranking Error Guards & Direct Struct Dispatch
            % Description: Exercises non-interactive CLI argument validation, JSON error
            %              paths, and direct struct dispatch without launching interactive input().

            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tmp_dir = fixture.Folder;

            % 1. Missing configFile
            testCase.verifyError(@() HERA.test.TestHelper.runQuietPreserveDiary( ...
                @() HERA.start_ranking('configFile', fullfile(tmp_dir, 'missing.json'), 'exitOnComplete', false)), ...
                'HERA:StartRanking:ConfigNotFound');

            % 2. JSON missing 'userInput' wrapper
            bad_wrap = fullfile(tmp_dir, 'bad_wrap.json');
            writelines(string(jsonencode(struct('wrongKey', struct('a', 1)))), bad_wrap);
            testCase.verifyError(@() HERA.test.TestHelper.runQuietPreserveDiary( ...
                @() HERA.start_ranking('configFile', bad_wrap, 'exitOnComplete', false)), ...
                'HERA:StartRanking:InvalidConfig');

            % 3. JSON with incomplete userInput (missing folderPath/output_dir) or missing fileType
            bad_inc = fullfile(tmp_dir, 'bad_inc.json');
            writelines(string(jsonencode(struct('userInput', struct('ranking_mode', 'M1')))), bad_inc);
            testCase.verifyError(@() HERA.test.TestHelper.runQuietPreserveDiary( ...
                @() HERA.start_ranking('configFile', bad_inc, 'exitOnComplete', false)), ...
                'HERA:StartRanking:IncompleteConfig');
            bad_ft = fullfile(tmp_dir, 'bad_ft.json');
            writelines(string(jsonencode(struct('userInput', struct('folderPath', tmp_dir, ...
                'fileType', '', 'metric_names', {{'M1'}}, 'ranking_mode', 'M1', 'output_dir', tmp_dir)))), bad_ft);
            testCase.verifyError(@() HERA.test.TestHelper.runQuietPreserveDiary( ...
                @() HERA.start_ranking('configFile', bad_ft, 'exitOnComplete', false)), ...
                'HERA:StartRanking:IncompleteConfig');

            % 4. Invalid sims, runtest, and convergence arguments
            for bad_sim = {'abc', '0', '-2', '1.5', '5+2i', ["10", "20"], NaN}
                testCase.verifyError(@() HERA.test.TestHelper.runQuietPreserveDiary( ...
                    @() HERA.start_ranking('sims', bad_sim{1}, 'exitOnComplete', false)), ...
                    'HERA:StartRanking:InvalidSims');
            end

            % Verify Summary normalizes 1-row JSON [M x 1] selected_permutations before checking permutation count
            [lang_sum, ~] = HERA.test.TestHelper.get_test_resources();
            orig_pause = pause('query');
            pause_guard = onCleanup(@() pause(orig_pause));
            pause('off');
            ui_sum = HERA.default();
            ui_sum.folderPath = tmp_dir;
            ui_sum.output_dir = tmp_dir;
            ui_sum.fileType = '.csv';
            ui_sum.metric_names = {'M1', 'M2'};
            ui_sum.ranking_mode = 'M1_M2';
            ui_sum.run_sensitivity_analysis = true;
            ui_sum.selected_permutations = [2; 1]; % jsondecode column vector for single-row [2, 1]
            ui_sum.config = ui_sum;
            sum_txt = HERA.test.TestHelper.captureOutput(@() HERA.start.Summary(ui_sum, true, lang_sum));
            clear pause_guard;
            testCase.verifyFalse(contains(sum_txt, '2 permutations'), ...
                'Single-row JSON [M x 1] selected_permutations must not display as M permutations');
            testCase.verifyError(@() HERA.test.TestHelper.runQuietPreserveDiary( ...
                @() HERA.start_ranking('runtest', 'bogus', 'exitOnComplete', false)), ...
                'HERA:StartRanking:InvalidRuntestArg');
            testCase.verifyError(@() HERA.test.TestHelper.runQuietPreserveDiary( ...
                @() HERA.start_ranking('runtest', 'false', 'exitOnComplete', false)), ...
                'HERA:StartRanking:InvalidArguments');
            testCase.verifyError(@() HERA.test.TestHelper.runQuietPreserveDiary( ...
                @() HERA.start_ranking('convergence', 'bad.jsn', 'exitOnComplete', false)), ...
                'HERA:StartRanking:InvalidConvergenceArg');

            % 5. Invalid argument combination (no action flag)
            testCase.verifyError(@() HERA.test.TestHelper.runQuietPreserveDiary( ...
                @() HERA.start_ranking('logPath', tmp_dir, 'exitOnComplete', false)), ...
                'HERA:StartRanking:InvalidArguments');

            % 6. Direct struct dispatch (lean 1-metric in-memory run)
            rng(17);
            out_dir = fullfile(tmp_dir, 'direct_struct_out');
            ui = struct( ...
                'custom_data', {{randn(12, 3) + [0, 3, 6]}}, ...
                'metric_names', {{'M1'}}, ...
                'dataset_names', {{'A', 'B', 'C'}}, ...
                'output_dir', out_dir, ...
                'create_reports', false, ...
                'quiet_mode', true, ...
                'run_power_analysis', false, ...
                'check_updates', false, ...
                'manual_B_thr', 20, ...
                'manual_B_ci', 20, ...
                'manual_B_rank', 20, ...
                'num_workers', 'auto', ...
                'reproducible', true, ...
                'seed', 17);
            HERA.test.TestHelper.runQuietPreserveDiary(@() HERA.start_ranking(ui));
            run_dirs = dir(fullfile(out_dir, 'Ranking_*'));
            testCase.verifyNotEmpty(run_dirs, 'Direct struct dispatch must create a Ranking_* output directory');
            testCase.verifyNotEmpty(dir(fullfile(out_dir, run_dirs(1).name, 'Output', 'data_*.json')));
        end

    end
end

function restore_env_state(origState, origLog, origStream)
    % RESTORE_ENV_STATE - Restores diary state and global RNG stream on exit.
    %
    % Inputs:
    %   origState  - (char) Prior diary state ('on' or 'off').
    %   origLog    - (char) Prior diary file path.
    %   origStream - (RandStream or empty) Prior global RNG stream to restore.
    diary('off');
    HERA.test.TestHelper.restoreDiary(origState, origLog);
    if ~isempty(origStream)
        RandStream.setGlobalStream(origStream);
    end
end
