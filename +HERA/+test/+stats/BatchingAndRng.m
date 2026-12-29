classdef BatchingAndRng
    % BATCHINGANDRNG - Statistical Tests for Memory-Aware Batching & Chunked RNG
    %
    % Description:
    %   Verifies exact bit-identity between multi-batch memory-constrained execution
    %   and single-batch vectorized execution across calculate_thresholds,
    %   calculate_bca_ci, bootstrap_ranking, and draw_chunked_indices.
    %   Invoked by the master orchestrator +HERA/+test/StatsTests.m.
    %
    % Scope:
    %   - calculate_thresholds: Multi-batch vs single-batch bit-identity
    %   - calculate_bca_ci: Multi-batch vs single-batch bit-identity (CI, z0, a)
    %   - bootstrap_ranking: Multi-batch vs single-batch bit-identity
    %   - draw_chunked_indices: Hardware-independent column equivalence across batch sizes
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_batching_thresholds_bit_identity(testCase, tempDir, styles, lang)
            % Case: Memory-Aware Batching Bit-Identity for calculate_thresholds
            % Description: Verifies genuine multi-batch splitting triggers for cfg_batch
            %              and produces bit-identical Delta and RelDiff thresholds.

            [n, all_data, ~, manual_B, cfg_batch, cfg_vec, s] = create_batching_fixture();

            % Verify that multi-batch splitting genuinely occurs for cfg_batch vs single-batch for cfg_vec
            [~, nb_batch] = HERA.run.get_batch_config(cfg_batch, manual_B, 1024);
            [~, nb_vec]   = HERA.run.get_batch_config(cfg_vec, manual_B, 1024);
            testCase.verifyGreaterThan(nb_batch, int32(1), 'cfg_batch must exercise genuine multi-batch splitting');
            testCase.verifyEqual(nb_vec, int32(1), 'cfg_vec must run in single-batch mode');

            s.reset();
            [d_t_b, r_t_b] = HERA.test.TestHelper.runQuiet(@() HERA.calculate_thresholds( ...
                all_data, n, cfg_batch, tempDir, manual_B, s, styles, lang));

            s.reset();
            [d_t_v, r_t_v] = HERA.test.TestHelper.runQuiet(@() HERA.calculate_thresholds( ...
                all_data, n, cfg_vec, tempDir, manual_B, s, styles, lang));

            % Exact bit-identity across hardware/RAM batch configurations
            testCase.verifyEqual(d_t_b, d_t_v, 'AbsTol', 0, 'Thresholds (Delta) must be bit-identical across batch sizes');
            testCase.verifyEqual(r_t_b, r_t_v, 'AbsTol', 0, 'Thresholds (Rel) must be bit-identical across batch sizes');
        end

        function test_batching_bca_ci_bit_identity(testCase, tempDir, styles, lang)
            % Case: Memory-Aware Batching Bit-Identity for calculate_bca_ci
            % Description: Verifies multi-batch and single-batch BCa CI, z0, acceleration,
            %              and Phase-1 auto-B stability estimates are exactly bit-identical.

            [n, all_data, ~, manual_B, cfg_batch, cfg_vec, s] = create_batching_fixture();
            d_vals_all = 0.5;
            rel_vals_all = 0.1;
            pair_idx_all = [1, 2];
            metric_names = {'M1'};
            base_name = 'BatchTest';

            %% 1. Phase-3 Final CI (Manual B)
            s.reset();
            [~, ci_batch, ~, z0_batch, a_batch] = HERA.test.TestHelper.runQuiet(@() HERA.calculate_bca_ci( ...
                all_data, d_vals_all, rel_vals_all, pair_idx_all, n, ...
                cfg_batch, metric_names, tempDir, tempDir, manual_B, s, styles, lang, base_name));

            s.reset();
            [~, ci_vec, ~, z0_vec, a_vec] = HERA.test.TestHelper.runQuiet(@() HERA.calculate_bca_ci( ...
                all_data, d_vals_all, rel_vals_all, pair_idx_all, n, ...
                cfg_vec, metric_names, tempDir, tempDir, manual_B, s, styles, lang, base_name));

            testCase.verifyEqual(ci_batch, ci_vec, 'AbsTol', 0, 'BCa CI must be bit-identical across batch sizes');
            testCase.verifyEqual(z0_batch, z0_vec, 'AbsTol', 0, 'BCa z0 must be bit-identical across batch sizes');
            testCase.verifyEqual(a_batch, a_vec, 'AbsTol', 0, 'BCa a must be bit-identical across batch sizes');

            %% 2. Phase-1 Stability Search + Phase-3 Final CI (Auto B)
            cfg_batch_p1 = cfg_batch;
            cfg_batch_p1.bootstrap_ci.B_start = 100;
            cfg_batch_p1.bootstrap_ci.B_step = 50;
            cfg_batch_p1.bootstrap_ci.B_end = 150;
            cfg_batch_p1.bootstrap_ci.n_trials = 2;
            cfg_vec_p1 = cfg_vec;
            cfg_vec_p1.bootstrap_ci = cfg_batch_p1.bootstrap_ci;

            s.reset();
            [B_p1_batch, ci_d_p1_batch, ci_r_p1_batch, z0_d_p1_batch, a_d_p1_batch, ~, ~, stab_p1_batch] = ...
                HERA.test.TestHelper.runQuiet(@() HERA.calculate_bca_ci( ...
                all_data, d_vals_all, rel_vals_all, pair_idx_all, n, ...
                cfg_batch_p1, metric_names, tempDir, tempDir, [], s, styles, lang, base_name));

            s.reset();
            [B_p1_vec, ci_d_p1_vec, ci_r_p1_vec, z0_d_p1_vec, a_d_p1_vec, ~, ~, stab_p1_vec] = ...
                HERA.test.TestHelper.runQuiet(@() HERA.calculate_bca_ci( ...
                all_data, d_vals_all, rel_vals_all, pair_idx_all, n, ...
                cfg_vec_p1, metric_names, tempDir, tempDir, [], s, styles, lang, base_name));

            testCase.verifyEqual(B_p1_batch, B_p1_vec, 'AbsTol', 0, 'Auto-B selection must be bit-identical across Phase-1 batch sizes');
            testCase.verifyEqual(stab_p1_batch.detailed_stability, stab_p1_vec.detailed_stability, 'AbsTol', 0, ...
                'Phase-1 detailed stability must be bit-identical across batch sizes');
            testCase.verifyEqual(ci_d_p1_batch, ci_d_p1_vec, 'AbsTol', 0, 'Auto-B Delta CI must be bit-identical across batch sizes');
            testCase.verifyEqual(ci_r_p1_batch, ci_r_p1_vec, 'AbsTol', 0, 'Auto-B RelDiff CI must be bit-identical across batch sizes');
            testCase.verifyEqual(z0_d_p1_batch, z0_d_p1_vec, 'AbsTol', 0, 'Auto-B z0 must be bit-identical across batch sizes');
            testCase.verifyEqual(a_d_p1_batch, a_d_p1_vec, 'AbsTol', 0, 'Auto-B acceleration must be bit-identical across batch sizes');
        end

        function test_batching_bootstrap_ranking_bit_identity(testCase, tempDir, styles, lang)
            % Case: Memory-Aware Batching Bit-Identity for bootstrap_ranking
            % Description: Verifies multi-batch and single-batch cluster-bootstrap rank
            %              distributions are exactly bit-identical.

            [n, ~, all_data_rank, manual_B, cfg_batch, cfg_vec, s] = create_batching_fixture();
            dataset_names = {'MethA', 'MethB', 'MethC', 'MethD'};
            final_rank = [1, 2, 3, 4];
            pair_idx_rank = nchoosek(1:4, 2);
            dummy_thresh = struct('d_thresh', 0.5, 'rel_thresh', 0.5);
            base_name = 'BatchTest';

            s.reset();
            rank_dist_b = HERA.test.TestHelper.runQuiet(@() HERA.bootstrap_ranking( ...
                all_data_rank, dummy_thresh, cfg_batch, dataset_names, final_rank, pair_idx_rank, n, ...
                tempDir, tempDir, manual_B, s, styles, lang, base_name));

            s.reset();
            rank_dist_v = HERA.test.TestHelper.runQuiet(@() HERA.bootstrap_ranking( ...
                all_data_rank, dummy_thresh, cfg_vec, dataset_names, final_rank, pair_idx_rank, n, ...
                tempDir, tempDir, manual_B, s, styles, lang, base_name));

            testCase.verifyEqual(rank_dist_b, rank_dist_v, 'AbsTol', 0, 'Ranking distribution must be bit-identical across batch sizes');
        end

        function test_draw_chunked_indices_invariance(testCase)
            % Case: Chunk-Aligned RNG Index Generation Invariance
            % Description: Verifies that draw_chunked_indices yields bit-identical columns
            %              across aligned (50) and unaligned (17, 100) batch sizes.

            s = RandStream('mlfg6331_64', 'Seed', 777);
            n_rows = 30;
            total_B = 137;
            chunk = 50;
            offset = 5000;

            %% 1. Full Single-Batch Draw
            idx_full = HERA.run.draw_chunked_indices(s, offset, n_rows, 1, total_B, chunk);

            %% 2. Compare Against Aligned & Unaligned Multi-Batch Draws
            for bs = [50, 17, 100]
                idx_split = zeros(n_rows, total_B, 'int32');
                col = 1;
                while col <= total_B
                    len = min(bs, total_B - col + 1);
                    idx_split(:, col:(col + len - 1)) = HERA.run.draw_chunked_indices(s, offset, n_rows, col, len, chunk);
                    col = col + len;
                end
                testCase.verifyEqual(idx_split, idx_full, sprintf('Batch size %d must be bit-identical to full draw', bs));
            end
        end

    end
end

function [n, all_data, all_data_rank, manual_B, cfg_batch, cfg_vec, s] = create_batching_fixture()
    % CREATE_BATCHING_FIXTURE - Builds deterministic fixtures for batching bit-identity tests.
    % Builds shared deterministic datasets, multi-batch/single-batch configs, and RNG stream.
    %
    % Outputs:
    %   n             - (double) Sample size per dataset (50).
    %   all_data      - (cell array) Single-metric 2-dataset matrix for threshold/BCa tests.
    %   all_data_rank - (cell array) Single-metric 4-dataset matrix for bootstrap ranking tests.
    %   manual_B      - (double) Fixed bootstrap count (250) exceeding chunk/batch size.
    %   cfg_batch     - (struct) Config forced into 5 x 50 multi-batch execution.
    %   cfg_vec       - (struct) Config forced into 1 x 250 single-batch execution.
    %   s             - (RandStream) Seeded mlfg6331_64 stream shared across compared runs.
    n = 50;
    rng(1001);

    d1 = randn(n, 1);
    d2 = randn(n, 1) + 0.5;
    all_data = {[d1, d2]};
    all_data_rank = {randn(n, 4)};

    % Exceeds min_batch_size/rng_chunk_size so multi-batch splitting actually triggers
    manual_B = 250;
    s = RandStream('mlfg6331_64', 'Seed', 9999);

    % cfg_batch: Tiny target_memory + min_batch_size=50 -> Forces 5 batches (5 x 50)
    cfg_batch = HERA.default();
    cfg_batch.timestamp = '20250101_000000';
    cfg_batch.create_reports = false;
    cfg_batch.create_csvs = false;
    cfg_batch.quiet_mode = true;
    cfg_batch.num_workers = 1;
    cfg_batch.system.target_memory = 0.000001;
    cfg_batch.system.min_batch_size = 50;
    cfg_batch.system.rng_chunk_size = 50;
    cfg_batch.system.respect_ram_over_min_batch = false;
    cfg_batch.bootstrap_ci.n_trials = 2;
    cfg_batch.metric_names = {'M1'};

    % cfg_vec: Target memory 10 GB + 4 workers -> Forces Single Batch (1 x 250)
    cfg_vec = cfg_batch;
    cfg_vec.num_workers = 4;
    cfg_vec.system.target_memory = 10000;
end
