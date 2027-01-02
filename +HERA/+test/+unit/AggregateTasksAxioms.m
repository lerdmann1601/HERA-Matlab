classdef AggregateTasksAxioms
    % AGGREGATETASKSAXIOMS - Mathematical Axiom, Invariance & Guard Unit Tests for Multi-Task Aggregation
    %
    % Description:
    %   Verifies all mathematical guarantees and fail-fast guards for:
    %     - HERA.stats.compute_weak_rank (noise immunity across all 7 HERA modes,
    %       Condorcet 3-cycle symmetry, exact mirror & column-order invariance, rank sum)
    %     - HERA.stats.aggregate_tasks (task- and column-permutation bit-identity,
    %       additive vs. soft_veto single-task collapse detection, Mid-p BC Score-CI
    %       discrete/constant guards, Piepho 2004 CLD anti-chaining, NaN-safe Kendall's
    %       tau_b on constant vectors, HERA win-resolution rho_t^win & common_subset
    %       re-ranking + matrix slicing, legacy raw fallback, and fail-fast error guards)
    %     - HERA.default().multitask, Utils.unwrap_multitask_struct, ConfigValidator
    %       multitask validators & sanitize_task_names.
    %   Invoked by the master orchestrator +HERA/+test/UnitTests.m.
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_compute_weak_rank_axioms(testCase, lang)
            % Case: compute_weak_rank Noise Immunity, Condorcet Symmetry & Invariance
            % Description: Verifies zero-win noise immunity across all 7 ranking modes,
            %              Condorcet 3-cycle symmetry, exact mirror & column-order
            %              invariance, rank sum N*(N+1)/2, and input guards.

            N = 5;
            ord = [3, 1, 5, 2, 4];
            zero_1 = {false(N)};
            zero_2 = {false(N), false(N)};
            zero_3 = {false(N), false(N), false(N)};

            %% 1. Zero-Win Noise Immunity Across All 7 HERA Ranking Modes
            mode_specs = { ...
                'M1',         zero_1; ...
                'M1_POOLED',  zero_3; ...
                'M1_M2',      zero_2; ...
                'M1_M3A',     zero_2; ...
                'M1_M3B',     zero_2; ...
                'M1_M2_M3',   zero_3; ...
                'M1_M3B_M3B', zero_3};
            expected_mid = repmat((N + 1) / 2, N, 1);
            for k = 1:size(mode_specs, 1)
                wr = HERA.stats.compute_weak_rank(ord, mode_specs{k, 2}, mode_specs{k, 1}, lang);
                testCase.verifyEqual(wr, expected_mid, 'AbsTol', 1e-12, ...
                    sprintf('Zero-win %s must produce uniform mid-ranks (N+1)/2', mode_specs{k, 1}));
                testCase.verifyEqual(sum(wr), N * (N + 1) / 2, 'AbsTol', 1e-12);
            end

            %% 2. Condorcet 3-Cycle Symmetry (M1, M1_POOLED, M1_M2)
            W_cyc = false(3);
            W_cyc(1, 2) = true; W_cyc(2, 3) = true; W_cyc(3, 1) = true;
            for mode_c = {'M1', 'M1_POOLED', 'M1_M2'}
                if strcmp(mode_c{1}, 'M1')
                    mats = {W_cyc};
                else
                    mats = {W_cyc, false(3)};
                end
                wr_c = HERA.stats.compute_weak_rank([1, 2, 3], mats, mode_c{1}, lang);
                testCase.verifyEqual(wr_c, [2; 2; 2], 'AbsTol', 1e-12, ...
                    sprintf('Condorcet 3-cycle in %s must be perfectly symmetric', mode_c{1}));
            end

            %% 3. Mirror Invariance, Column-Order Invariance & Semiorder Monotonicity
            % Non-transitive neutral interval order: (1,2) neutral, (2,3) neutral, (1,3) separated via M2,
            % and model 4 separated from all via M1.
            W1_semi = false(4);
            W1_semi(1:3, 4) = true; % Models 1,2,3 each beat 4 -> m1_wins = [1; 1; 1; 0]
            W2_semi = false(4);
            W2_semi(1, 3) = true;   % Separates (1, 3), leaving (1,2) and (2,3) neutral
            ord_semi = [1, 2, 3, 4];
            wr_semi = HERA.stats.compute_weak_rank(ord_semi, {W1_semi, W2_semi}, 'M1_M2', lang);
            % Top-down: {1,2}->1.5, {3}->3, {4}->4; Bottom-up: {1}->1, {2,3}->2.5, {4}->4 -> avg [1.25, 2.0, 2.75, 4.0]
            testCase.verifyEqual(wr_semi, [1.25; 2.0; 2.75; 4.0], 'AbsTol', 1e-12);
            testCase.verifyEqual(sum(wr_semi), 10, 'AbsTol', 1e-12);
            testCase.verifyTrue(all(diff(wr_semi(ord_semi)) >= -1e-12), 'Weak ranks must be monotone along final_order');

            % Exact mirror invariance: reverse order & flip wins -> weak_rank_rev = (N + 1) - weak_rank
            ord_mir = fliplr(ord_semi);
            W1_mir = false(4);
            W1_mir(4, 1:3) = true; % Model 4 beats 1,2,3 -> m1_wins = [0; 0; 0; 3]
            W2_mir = W2_semi';
            wr_mir = HERA.stats.compute_weak_rank(ord_mir, {W1_mir, W2_mir}, 'M1_M2', lang);
            testCase.verifyEqual(wr_mir, (4 + 1) - wr_semi, 'AbsTol', 1e-12, ...
                'Multi-stage weak_rank must satisfy exact mirror invariance');

            % Column-order permutation invariance
            perm = [3, 4, 1, 2];
            inv_perm = zeros(1, 4);
            inv_perm(perm) = 1:4;
            ord_p = inv_perm(ord_semi);
            wr_p = HERA.stats.compute_weak_rank(ord_p, {W1_semi(perm, perm), W2_semi(perm, perm)}, 'M1_M2', lang);
            testCase.verifyEqual(wr_p, wr_semi(perm), 'AbsTol', 1e-12, ...
                'compute_weak_rank must be strictly invariant to column permutations');

            % M1_POOLED mirror invariance
            W_p1 = false(4); W_p1(1, 2:4) = true; W_p1(2, 4) = true;
            W_p2 = false(4); W_p2(2, 3) = true;
            wr_pool = HERA.stats.compute_weak_rank([1, 2, 3, 4], {W_p1, W_p2}, 'M1_POOLED', lang);
            wr_pool_m = HERA.stats.compute_weak_rank([4, 3, 2, 1], {W_p1', W_p2'}, 'M1_POOLED', lang);
            testCase.verifyEqual(wr_pool_m, 5 - wr_pool, 'AbsTol', 1e-12);

            %% 4. Stage-2/3 Directional Semantics, Neutrality Gating & Cycle Rollback
            % 4a. M1_M2 override + collateral swap: M1 has 1>2>3 (wins=[2,1,0]), M2 only overrides 3>1 -> ord=[3,2,1].
            % Only W2(3,1) supports final_order; contradictory M1 wins on (3,2)/(2,1) must not create false separation.
            W1_ov = triu(true(3), 1);
            W2_ov = false(3); W2_ov(3, 1) = true;
            wr_ov = HERA.stats.compute_weak_rank([3, 2, 1], {W1_ov, W2_ov}, 'M1_M2', lang);
            testCase.verifyEqual(wr_ov, [2.75; 2.0; 1.25], 'AbsTol', 1e-12, ...
                'M1_M2 directional separation must honor M2 override without counting contradictory M1 wins');

            % 4b. Stage-2 cycle rollback (M1_M2 & M1_M2_M3): M1 neutral, M2 is a 3-cycle rolled back to [1,2,3].
            % Backward edge in tril(W2_ord,-1) detects rollback -> tied [2;2;2] in M1_M2; M3 still separates M2-neutral pair.
            wr_rb2 = HERA.stats.compute_weak_rank([1, 2, 3], {false(3), W_cyc}, 'M1_M2', lang);
            testCase.verifyEqual(wr_rb2, [2; 2; 2], 'AbsTol', 1e-12, ...
                'Rolled-back M2 cycle on neutral M1 must collapse to uniform mid-ranks');
            W2_rb4 = false(4); W2_rb4(1:3, 1:3) = W_cyc;
            W3_rb4 = false(4); W3_rb4(3, 4) = true; % Pair (3,4) is M2-neutral -> Stage 3 still active
            wr_rb3 = HERA.stats.compute_weak_rank([1, 2, 3, 4], {false(4), W2_rb4, W3_rb4}, 'M1_M2_M3', lang);
            testCase.verifyTrue(wr_rb3(3) < wr_rb3(4) && wr_rb3(1) == wr_rb3(2), ...
                'M1_M2_M3 rollback must suppress rolled-back M2 cycle while keeping M2-neutral M3 separation');

            % 4c. Stage-3A directional guard: has_moved leaves 1 ahead of 3 in [2,1,3] despite W2(3,1)=true.
            W2_3a = false(3); W2_3a(2, 1) = true; W2_3a(3, 1) = true;
            wr_3a = HERA.stats.compute_weak_rank([2, 1, 3], {false(3), W2_3a}, 'M1_M3A', lang);
            testCase.verifyEqual(wr_3a, [2.5; 1.0; 2.5], 'AbsTol', 1e-12, ...
                'Stage 3A must not reward model 1 over model 3 using backward win W2(3,1)');

            % 4d. Strict neutrality gating (M1_M3A, M1_M3B, M1_M3B_M3B): blocked M2 on non-neutral M1 cycle must not separate.
            W2_blk = false(3); W2_blk(1, 2) = true;
            for mode_n = {'M1_M3A', 'M1_M3B'}
                wr_blk = HERA.stats.compute_weak_rank([1, 2, 3], {W_cyc, W2_blk}, mode_n{1}, lang);
                testCase.verifyEqual(wr_blk, [2; 2; 2], 'AbsTol', 1e-12, ...
                    sprintf('%s must mask M2 wins on non-neutral M1 pairs', mode_n{1}));
            end
            W3_blk = false(3); W3_blk(2, 3) = true;
            wr_blk3 = HERA.stats.compute_weak_rank([1, 2, 3], {W_cyc, W2_blk, W3_blk}, 'M1_M3B_M3B', lang);
            testCase.verifyEqual(wr_blk3, [2; 2; 2], 'AbsTol', 1e-12, ...
                'M1_M3B_M3B must mask M2 and M3 wins whenever higher-priority metrics are non-neutral');

            % 4d-ii. Stage-3B Condorcet cycle vs. acyclic wins (M1_M3B): {1,2,3} form an M2 3-cycle and
            % beat {4,5} acyclically (with 4>5). Cycle collapses to [2;2;2] while acyclic wins stay [4;5].
            W2_s3c = false(5);
            W2_s3c(1:3, 1:3) = W_cyc;
            W2_s3c(1:3, 4:5) = true;
            W2_s3c(4, 5) = true;
            wr_s3c = HERA.stats.compute_weak_rank([1, 2, 3, 4, 5], {false(5), W2_s3c}, 'M1_M3B', lang);
            testCase.verifyEqual(wr_s3c, [2; 2; 2; 4; 5], 'AbsTol', 1e-12, ...
                'Stage 3B must collapse Condorcet cycle edges symmetrically while preserving acyclic wins');

            % Non-cycle blocked backward edge in Stage 3B: M1 has 1>2 only (neutral(1,3)=true), M2 has 3>1 & 2>3.
            % Backward W2(3,1) is acyclic in (neutral_m1 & W2) -> valid forward M2 win 2>3 stays intact.
            W1_nb = false(3); W1_nb(1, 2) = true;
            W2_nb = false(3); W2_nb(3, 1) = true; W2_nb(2, 3) = true;
            wr_nb = HERA.stats.compute_weak_rank([1, 2, 3], {W1_nb, W2_nb}, 'M1_M3B', lang);
            testCase.verifyEqual(wr_nb, [1; 2; 3], 'AbsTol', 1e-12, ...
                'Acyclic blocked backward edge in Stage 3B must not suppress valid forward M2 win 2>3');

            % 4e. All 3 stages active together in M1_M2_M3 + permissive 1- and 2-metric M1_M2_M3 paths.
            % Stage 1: 1>2 (wins1=[1,0,0,0]); Stage 2: {3,4} override {1,2}; Stage 3: 4>3 on M2-neutral pair -> ord=[4,3,1,2].
            W1_all = false(4); W1_all(1, 2) = true;
            W2_all = false(4); W2_all(3:4, 1:2) = true;
            W3_all = false(4); W3_all(4, 3) = true;
            wr_all = HERA.stats.compute_weak_rank([4, 3, 1, 2], {W1_all, W2_all, W3_all}, 'M1_M2_M3', lang);
            testCase.verifyEqual(wr_all, [3; 4; 2; 1], 'AbsTol', 1e-12, ...
                'M1_M2_M3 must combine Stage 1, Stage 2 override, and Stage 3 refinement cleanly');
            testCase.verifyEqual(HERA.stats.compute_weak_rank([1, 2, 3], {W1_ov}, 'M1_M2_M3', lang), [1; 2; 3], 'AbsTol', 1e-12);
            testCase.verifyEqual(HERA.stats.compute_weak_rank([3, 2, 1], {W1_ov, W2_ov}, 'M1_M2_M3', lang), wr_ov, 'AbsTol', 1e-12);

            %% 5. Single-Model Edge Case & Input Guards
            testCase.verifyEqual(HERA.stats.compute_weak_rank(1, {false(1)}, 'M1', lang), 1);
            testCase.verifyError(@() HERA.stats.compute_weak_rank([1, 1, 2], {false(3)}, 'M1', lang), ...
                'HERA:Stats:ComputeWeakRank:InvalidOrder');
            testCase.verifyError(@() HERA.stats.compute_weak_rank([1, 2, 3], {false(2)}, 'M1', lang), ...
                'HERA:Stats:ComputeWeakRank:InvalidMatrices');
            testCase.verifyError(@() HERA.stats.compute_weak_rank([1, 2], {[0, NaN; 0, 0]}, 'M1', lang), ...
                'HERA:Stats:ComputeWeakRank:InvalidMatrices');
            testCase.verifyError(@() HERA.stats.compute_weak_rank([1, 2], {false(2)}, 'M1_M2', lang), ...
                'HERA:Stats:ComputeWeakRank:InvalidMatrices');
            testCase.verifyError(@() HERA.stats.compute_weak_rank([1, 2], {false(2), false(2)}, 'M1_M3B_M3B', lang), ...
                'HERA:Stats:ComputeWeakRank:InvalidMatrices');
            testCase.verifyError(@() HERA.stats.compute_weak_rank([1, 2], {false(2)}, 'M1_POOLED', lang), ...
                'HERA:Stats:ComputeWeakRank:InvalidMatrices');
            testCase.verifyError(@() HERA.stats.compute_weak_rank([1, 2], {false(2)}, 'INVALID_MODE', lang), ...
                'HERA:Stats:ComputeWeakRank:InvalidMode');
        end

        function test_invariance_collapse_and_noise_immunity(testCase, lang)
            % Case: Permutation Bit-Identity, Soft-Veto Collapse Detection & Zero-Win Noise Immunity
            % Description: Verifies exact bit-identity under task & column permutations,
            %              symmetry between additive/soft_veto primary/shadow modes, collapse
            %              flag triggering, and zero false-veto on pure-noise weak-rank tasks.

            names = {'Model_A', 'Model_B', 'Model_C', 'Model_D'};

            % Task 1-3: Model_A dominates on Tasks 1-2 (rank 1) but collapses to rank 4 on Task 3;
            % Model_B is consistently rank 2 across all tasks -> additive ranks A ~ B, soft_veto penalizes A.
            t1 = make_task('Liver', names, [1; 2; 3; 4], [1, 1, 2, 1; 2, 2, 1, 2; 3, 3, 3, 4; 4, 4, 4, 3], ...
                {triu(true(4), 1)}, 'M1', 30);
            t2 = make_task('Brain', names, [1; 2; 3; 4], [1, 1, 1, 2; 2, 2, 2, 1; 3, 3, 4, 3; 4, 4, 3, 4], ...
                {triu(true(4), 1)}, 'M1_M2', 40);
            t3 = make_task('Lung', names, [4; 1; 2; 3], [4, 4, 3, 4; 1, 1, 1, 2; 2, 2, 2, 1; 3, 3, 4, 3], ...
                {make_win_from_order([2, 3, 4, 1])}, 'M1_M2_M3', 25);

            % 4 tasks to sharpen additive vs. soft_veto collapse: A = [1, 1, 1, 4], B = [2, 2, 2, 1], C = [3, 3, 3, 2], D = [4, 4, 4, 3]
            % Additive scores: A = (1+1+1-1)/4 = 0.5, B = (1/3+1/3+1/3+1)/4 = 0.5 (tie broken by worst task: B worst=2 < A worst=4)
            % Wait: construct A slightly ahead additively (rank 1) while dropping >= 2 ranks under soft_veto!
            % N = 5: A = [1, 1, 1, 5] -> s_add = (1+1+1-1)/4 = 0.50; u = [1, 1, 1, 0.2] -> S_sv = 0.2^0.25 = 0.6687
            %        B = [2, 2, 2, 2] -> s_add = 0.50; u = [0.8, 0.8, 0.8, 0.8] -> S_sv = 0.8000
            %        C = [3, 2, 2, 1] -> s_add = (0+0.5+0.5+1)/4 = 0.50
            % Use 5 tasks, N = 5 so A is rank 1 additively and rank 3 under soft_veto (drop = +2 >= collapse_rank_drop):
            % A: [1, 1, 1, 1, 5] -> mean_s = (4 - 1)/5 = 0.60, S_sv = (1^4 * 0.2)^0.2 = 0.7248
            % B: [2, 2, 2, 2, 1] -> mean_s = (2 + 1)/5 = 0.60? Make B = [2, 2, 2, 2, 2] -> mean_s = 0.50, S_sv = 0.8000
            % C: [2.5, 2.5, 2, 2, 2] -> mean_s = (0.25+0.25+0.5+0.5+0.5)/5 = 0.40, S_sv = (0.7^2 * 0.8^3)^0.2 = 0.7584
            % D: [4, 4, 4, 4, 3] -> mean_s = -0.40, S_sv = 0.4317
            % E: [5, 5, 5, 5, 4] -> mean_s = -0.90, S_sv = 0.2297
            % Check ranks:
            %   Additive:  A (0.60, R1) > B (0.50, R2) > C (0.40, R3) > D (-0.40, R4) > E (-0.90, R5)
            %   Soft-Veto: B (0.800, R1) > C (0.758, R2) > A (0.725, R3) > D (0.432, R4) > E (0.230, R5)
            %   Shift for A: 3 - 1 = +2 >= 2 -> Collapse_Flag(A) == true!
            names5 = {'Model_A', 'Model_B', 'Model_C', 'Model_D', 'Model_E'};
            r_mat = [ ...
                1,   1,   1, 1, 5; ...
                2,   2,   2, 2, 2; ...
                2.5, 2.5, 2, 2, 2; ...
                4,   4,   4, 4, 3; ...
                5,   5,   5, 5, 4];
            tasks5 = cell(1, 5);
            t_labels = {'Organ_1', 'Organ_2', 'Organ_3', 'Organ_4', 'Organ_5'};
            for t = 1:5
                r_col = r_mat(:, t);
                b_mat = repmat(r_col, 1, 20);
                W_t = (r_col < r_col');
                tasks5{t} = make_task(t_labels{t}, names5, r_col, b_mat, {W_t}, 'M1_M2', 50);
            end

            res_add = HERA.stats.aggregate_tasks(tasks5, 'Mode', 'additive', 'B_agg', 300, ...
                'Seed', 42, 'CollapseRankDrop', 2, 'Quiet', true, 'Lang', lang);
            testCase.verifyEqual(res_add.rank_add(:)', [1, 2, 3, 4, 5], 'AbsTol', 1e-12);
            testCase.verifyEqual(res_add.rank_sv(:)', [3, 1, 2, 4, 5], 'AbsTol', 1e-12);
            testCase.verifyEqual(res_add.rank_shift_shadow(1), 2, 'AbsTol', 1e-12);
            testCase.verifyTrue(res_add.collapse_flag(1), 'Model_A must trigger Collapse_Flag (+2 rank drop in soft_veto)');
            testCase.verifyFalse(any(res_add.collapse_flag(2:5)));

            % Primary/Shadow Symmetry: running with Mode='soft_veto' yields exact reciprocal ranks
            res_sv = HERA.stats.aggregate_tasks(tasks5, 'Mode', 'soft_veto', 'B_agg', 300, ...
                'Seed', 42, 'CollapseRankDrop', 2, 'Quiet', true, 'Lang', lang);
            testCase.verifyEqual(res_sv.final_rank, res_add.shadow_rank, 'AbsTol', 1e-12);
            testCase.verifyEqual(res_sv.shadow_rank, res_add.final_rank, 'AbsTol', 1e-12);
            testCase.verifyEqual(res_sv.collapse_flag, res_add.collapse_flag);

            %% Task-Permutation & Column-Permutation Exact Bit-Identity
            res_base = HERA.stats.aggregate_tasks({t1, t2, t3}, 'Mode', 'additive', 'B_agg', 400, ...
                'Seed', 77, 'RngChunkSize', 100, 'Quiet', true, 'Lang', lang);

            % Permute tasks [3, 1, 2] AND permute model columns differently in every task!
            p1 = [4, 2, 1, 3];
            p2 = [2, 4, 3, 1];
            p3 = [3, 1, 4, 2];
            tasks_perm = {permute_task(t3, p3), permute_task(t1, p1), permute_task(t2, p2)};
            res_perm = HERA.stats.aggregate_tasks(tasks_perm, 'Mode', 'additive', 'B_agg', 400, ...
                'Seed', 77, 'RngChunkSize', 100, 'Quiet', true, 'Lang', lang);

            [~, align_idx] = ismember(res_base.method_names, res_perm.method_names);
            testCase.verifyEqual(res_perm.scores(align_idx), res_base.scores, 'AbsTol', 1e-15, ...
                'Aggregate scores must be bit-identical under task and column permutations');
            testCase.verifyEqual(res_perm.final_rank(align_idx), res_base.final_rank, 'AbsTol', 1e-15);
            testCase.verifyEqual(res_perm.score_ci_lower(align_idx), res_base.score_ci_lower, 'AbsTol', 1e-15);
            testCase.verifyEqual(res_perm.score_ci_upper(align_idx), res_base.score_ci_upper, 'AbsTol', 1e-15);
            testCase.verifyEqual(res_perm.score_bc_z0(align_idx), res_base.score_bc_z0, 'AbsTol', 1e-15);
            testCase.verifyEqual(res_perm.dominance_matrix(align_idx, align_idx), res_base.dominance_matrix, 'AbsTol', 1e-15);
            testCase.verifyEqual(res_perm.cld_groups(align_idx), res_base.cld_groups);
            testCase.verifyEqual(res_perm.meta.loo_stability_pct, res_base.meta.loo_stability_pct, 'AbsTol', 1e-15);

            % Chunk-size invariance: RngChunkSize=100 vs RngChunkSize=100 gives identical seed;
            % check reproducibility when re-run with same seed.
            res_rep = HERA.stats.aggregate_tasks({t1, t2, t3}, 'Mode', 'additive', 'B_agg', 400, ...
                'Seed', 77, 'RngChunkSize', 100, 'Quiet', true, 'Lang', lang);
            testCase.verifyEqual(res_rep.boot_scores, res_base.boot_scores);

            %% Pure-Noise Task Zero-Veto Immunity via Weak Ranks
            % Task 1: clean separation A > B > C > D; Task 2: pure noise (0 HERA wins -> weak_rank = 2.5)
            r_noise = repmat(2.5, 4, 1);
            t_clean = make_task('Signal', names, [1; 2; 3; 4], repmat([1; 2; 3; 4], 1, 20), {triu(true(4), 1)}, 'M1', 40);
            t_noise = make_task('Noise', names, r_noise, repmat(r_noise, 1, 20), {false(4)}, 'M1', 40);
            res_noise = HERA.stats.aggregate_tasks({t_clean, t_noise}, 'Mode', 'soft_veto', 'B_agg', 200, ...
                'Seed', 12, 'Quiet', true, 'Lang', lang);
            testCase.verifyEqual(res_noise.task_scores(:, 2), zeros(4, 1), 'AbsTol', 1e-12, ...
                'Pure-noise weak-rank task must map to exact s = 0 for all models');
            testCase.verifyEqual(res_noise.final_rank(:)', [1, 2, 3, 4], 'AbsTol', 1e-12, ...
                'Pure-noise weak-rank task must never invert or collapse soft_veto ranking');
            testCase.verifyFalse(any(res_noise.collapse_flag));
            testCase.verifyEqual(res_noise.tasks(2).Resolution_Rate, 0, 'AbsTol', 1e-12);
            testCase.verifyTrue(res_noise.tasks(2).Low_Resolution_Flag);
        end

        function test_bcci_cld_kendall_resolution_and_subset(testCase, lang)
            % Case: Mid-p BC-CI, Piepho CLD Anti-Chaining, Kendall tau_b, rho_t^win & common_subset
            % Description: Verifies Mid-p BC-CI (symmetric discrete -> z0=0, constant -> degenerate),
            %              Piepho CLD preventing chaining (A~B, B~C, A>C -> a, ab, b), constant-LOO
            %              Kendall tau_b (never NaN), exact rho_t^win slicing under common_subset,
            %              and legacy raw fallback.

            %% 1. Mid-p BC-CI: Constant Distribution & Symmetric Discrete Distribution (z0 = 0)
            names3 = {'A', 'B', 'C'};
            % Constant bootstrap ranks -> degenerate CI [score, score], z0 = 0
            tc1 = make_task('T1', names3, [1; 2; 3], repmat([1; 2; 3], 1, 10), {triu(true(3), 1)}, 'M1', 20);
            tc2 = make_task('T2', names3, [1; 2; 3], repmat([1; 2; 3], 1, 10), {triu(true(3), 1)}, 'M1', 20);
            res_const = HERA.stats.aggregate_tasks({tc1, tc2}, 'Mode', 'additive', 'B_agg', 200, ...
                'Seed', 5, 'Quiet', true, 'Lang', lang);
            testCase.verifyEqual(res_const.score_bc_z0, [0; 0; 0], 'AbsTol', 1e-12);
            testCase.verifyEqual(res_const.score_ci_lower, res_const.scores, 'AbsTol', 1e-12);
            testCase.verifyEqual(res_const.score_ci_upper, res_const.scores, 'AbsTol', 1e-12);
            % Both LOO runs produce exact same [1; 2; 3] -> tau_b = 1, leverage = 0, stability = 100%
            testCase.verifyEqual(res_const.meta.loo_stability_pct, 100.0, 'AbsTol', 1e-12);

            % Symmetric discrete bootstrap distribution around point score:
            % Task 1 & 2 both have point rank [2; 2; 2] (score 0) and symmetric draws [1,2,2,3] for Model A & B.
            % Under Mid-p BC-CI, exact ties at theta_hat contribute weight 0.5 -> z0 stays centered near 0.
            b_sym = [1, 2, 2, 3; 2, 1, 3, 2; 3, 3, 1, 1];
            ts1 = make_task('S1', names3, [2; 2; 2], b_sym, {false(3)}, 'M1', 20);
            ts2 = make_task('S2', names3, [2; 2; 2], b_sym, {false(3)}, 'M1', 20);
            res_sym = HERA.stats.aggregate_tasks({ts1, ts2}, 'Mode', 'additive', 'B_agg', 2000, ...
                'Seed', 11, 'Quiet', true, 'Lang', lang);
            testCase.verifyLessThan(abs(res_sym.score_bc_z0(1)), 0.1, ...
                'Mid-p BC-CI on symmetric discrete distribution must stay centered near z0 = 0');
            testCase.verifyTrue(all(isfinite([res_sym.tasks.LOO_Kendall_Tau_b])));

            % All-tied pure-noise tasks: both full and LOO rankings are constant [2; 2; 2] -> tau_b = 1 (never NaN)
            tn1 = make_task('N1', names3, [2; 2; 2], repmat([2; 2; 2], 1, 10), {false(3)}, 'M1', 20);
            tn2 = make_task('N2', names3, [2; 2; 2], repmat([2; 2; 2], 1, 10), {false(3)}, 'M1', 20);
            res_all_tied = HERA.stats.aggregate_tasks({tn1, tn2}, 'Mode', 'additive', 'B_agg', 200, ...
                'Seed', 11, 'Quiet', true, 'Lang', lang);
            testCase.verifyEqual(res_all_tied.final_rank, [2; 2; 2], 'AbsTol', 1e-12);
            testCase.verifyEqual(res_all_tied.cld_groups, {'a'; 'a'; 'a'});
            testCase.verifyEqual([res_all_tied.tasks.LOO_Kendall_Tau_b], [1, 1], 'AbsTol', 1e-12, ...
                'Kendall tau_b between identical constant rank vectors must be 1 (never NaN)');
            testCase.verifyEqual(res_all_tied.meta.loo_stability_pct, 100.0, 'AbsTol', 1e-12);

            % Exactly one constant LOO ranking: Task 1 has signal [1;2;3], Task 2 is all-tied [2;2;2].
            % Leaving out Task 1 leaves constant [2;2;2] vs full [1;2;3] -> tau_b = 0 (never NaN), leverage = 0.5!
            res_half = HERA.stats.aggregate_tasks({tc1, tn2}, 'Mode', 'additive', 'B_agg', 200, ...
                'Seed', 11, 'Quiet', true, 'Lang', lang);
            testCase.verifyEqual(res_half.tasks(1).LOO_Kendall_Tau_b, 0.0, 'AbsTol', 1e-12, ...
                'Kendall tau_b between non-constant and constant rank vector must be 0 (never NaN)');
            testCase.verifyEqual(res_half.tasks(1).LOO_Leverage, 0.5, 'AbsTol', 1e-12);
            testCase.verifyEqual(res_half.tasks(2).LOO_Kendall_Tau_b, 1.0, 'AbsTol', 1e-12);

            % Tie-breaking Stage 1 (Worst-Task Rank): A = [1, 3] (mean 2, worst 3) vs B = [2, 2] (mean 2, worst 2)
            tt1 = make_task('Tie1', names3, [1; 2; 3], repmat([1; 2; 3], 1, 10), {triu(true(3), 1)}, 'M1', 20);
            tt2 = make_task('Tie2', names3, [3; 2; 1], repmat([3; 2; 1], 1, 10), {tril(true(3), -1)}, 'M1', 20);
            res_tie = HERA.stats.aggregate_tasks({tt1, tt2}, 'Mode', 'additive', 'B_agg', 200, ...
                'Seed', 13, 'Quiet', true, 'Lang', lang);
            testCase.verifyEqual(res_tie.final_rank(:)', [2.5, 1, 2.5], 'AbsTol', 1e-12, ...
                'Stage-1 tie-break must rank B (worst=2) ahead of tied A/C (worst=3, mid-rank=2.5)');

            %% 2. Piepho (2004) CLD Anti-Chaining: A ~ B, B ~ C, P(A > C) >= 97.5% -> a, ab, b
            % Construct 2 tasks where in every bootstrap draw A > C (so P(A > C) = 1.0 >= 0.975),
            % while B flips between rank 1 and rank 3 across draws so P(A > B) ~ 0.5 and P(B > C) ~ 0.5.
            b_chain = [ ...
                1, 2, 1, 2, 1, 2, 1, 2, 1, 2; ... % A always ahead of C (1 vs 2, or 2 vs 3)
                3, 1, 3, 1, 3, 1, 3, 1, 3, 1; ... % B alternates between rank 1 and rank 3
                2, 3, 2, 3, 2, 3, 2, 3, 2, 3];    % C always behind A
            t_ch1 = make_task('Ch1', names3, [1; 2; 3], b_chain, {triu(true(3), 1)}, 'M1', 30);
            t_ch2 = make_task('Ch2', names3, [1; 2; 3], b_chain, {triu(true(3), 1)}, 'M1', 30);
            res_cld = HERA.stats.aggregate_tasks({t_ch1, t_ch2}, 'Mode', 'additive', 'B_agg', 1000, ...
                'Seed', 19, 'Quiet', true, 'Lang', lang);
            testCase.verifyEqual(res_cld.dominance_matrix(1, 3), 1.0, 'AbsTol', 1e-12);
            testCase.verifyGreaterThan(res_cld.dominance_matrix(1, 2), 0.2);
            testCase.verifyLessThan(res_cld.dominance_matrix(1, 2), 0.8);
            testCase.verifyEqual(res_cld.cld_groups, {'a'; 'ab'; 'b'}, ...
                'Piepho (2004) CLD must prevent chaining and assign a, ab, b when A~B, B~C, A>C');

            %% 3. common_subset Re-Ranking & HERA Win-Matrix Slicing (Exact rho_t^win)
            % Task 1 has 4 models {A, B, C, X} where X wins against everyone (3 wins), while A, B, C have ONLY (A > C).
            % Task 2 has 3 models {A, B, C} with all 3 pairs resolved.
            % Under common_subset -> {A, B, C}:
            %   Task 1 original ranks [2, 3, 4, 1] -> re-ranked on [1, 3] = [1, 2, 3]!
            %   Task 1 sliced win matrix on {A, B, C} has only 1 of 3 pairs resolved -> rho_1^win = 1/3!
            W_sub1 = false(4);
            W_sub1(4, 1:3) = true; % X beats A, B, C (will be sliced out!)
            W_sub1(1, 3) = true;   % A beats C (survives slicing -> 1/3 resolved pairs)
            t_s1 = make_task('Sub1', {'A', 'B', 'C', 'X'}, [2; 3; 4; 1], repmat([2; 3; 4; 1], 1, 10), {W_sub1}, 'M1', 25);
            t_s2 = make_task('Sub2', {'A', 'B', 'C'}, [1; 2; 3], repmat([1; 2; 3], 1, 10), {triu(true(3), 1)}, 'M1', 25);
            res_sub = HERA.stats.aggregate_tasks({t_s1, t_s2}, 'MissingModels', 'common_subset', ...
                'B_agg', 200, 'Seed', 7, 'Quiet', true, 'Lang', lang);
            testCase.verifyEqual(res_sub.method_names, {'A', 'B', 'C'});
            testCase.verifyEqual(res_sub.task_ranks(:, 1), [1; 2; 3], 'AbsTol', 1e-12, ...
                'common_subset must re-rank surviving models onto [1, N_common]');
            testCase.verifyEqual(res_sub.tasks(1).Resolution_Rate, 1 / 3, 'AbsTol', 1e-12, ...
                'common_subset must slice all_sig_matrices before computing rho_t^win');
            testCase.verifyEqual(res_sub.tasks(1).Resolution_Source, 'hera_wins');
            testCase.verifyTrue(res_sub.meta.missing_models_info.was_subsetted);
            testCase.verifyEqual(res_sub.meta.missing_models_info.dropped_models, {'X'});

            %% 4. Legacy Raw Fallback & Minimal-Struct Resolution Fallbacks (weak_ranks & boot_dominance)
            t_leg1 = struct('name', 'Leg1', 'method_names', {{'A', 'B', 'C'}}, ...
                'final_rank', [1; 2; 3], 'final_bootstrap_ranks', repmat([1; 2; 3], 1, 20));
            t_leg2 = struct('name', 'Leg2', 'method_names', {{'A', 'B', 'C'}}, ...
                'final_rank', [1.5; 1.5; 3], 'final_bootstrap_ranks', repmat([1.5; 1.5; 3], 1, 20));
            res_leg = HERA.stats.aggregate_tasks({t_leg1, t_leg2}, 'RankSource', 'auto', ...
                'B_agg', 200, 'Seed', 3, 'Quiet', true, 'Lang', lang);
            testCase.verifyEqual(res_leg.meta.rank_source_used, 'raw');
            testCase.verifyEqual(res_leg.tasks(1).Resolution_Source, 'boot_dominance');
            testCase.verifyEqual(res_leg.tasks(1).Resolution_Rate, 1.0, 'AbsTol', 1e-12);
            testCase.verifyEqual(res_leg.tasks(2).Resolution_Source, 'weak_ranks');
            testCase.verifyEqual(res_leg.tasks(2).Resolution_Rate, 2 / 3, 'AbsTol', 1e-12);
            % Explicit RankSource='weak' on legacy input must fail fast
            testCase.verifyError(@() HERA.stats.aggregate_tasks({t_leg1, t_leg2}, 'RankSource', 'weak', ...
                'B_agg', 200, 'Quiet', true, 'Lang', lang), 'HERA:MultiTask:WeakRankUnavailable');
        end

        function test_fail_fast_guards_defaults_and_validators(testCase, lang)
            % Case: Fail-Fast Kernel Guards, Multi-Task Defaults & ConfigValidator Helpers
            % Description: Verifies all fail-fast error IDs (T<2, N<2, duplicate names,
            %              strict missing models, complex/NaN/out-of-range ranks, empty B_t),
            %              defaults.multitask, Utils.unwrap_multitask_struct, sanitize_task_names,
            %              and ConfigValidator.validate_multitask_config.

            import HERA.start.ConfigValidator
            import HERA.start.Utils

            names = {'A', 'B', 'C'};
            t_ok = make_task('T1', names, [1; 2; 3], repmat([1; 2; 3], 1, 10), {triu(true(3), 1)}, 'M1', 20);
            t_ok2 = make_task('T2', names, [1; 2; 3], repmat([1; 2; 3], 1, 10), {triu(true(3), 1)}, 'M1', 20);

            %% 1. Kernel Fail-Fast Error Guards
            testCase.verifyError(@() HERA.stats.aggregate_tasks({t_ok}, 'Quiet', true, 'Lang', lang), ...
                'HERA:MultiTask:InsufficientTasks');

            t_one_m = struct('name', 'T1', 'method_names', {{'A'}}, 'final_rank', 1, 'final_bootstrap_ranks', [1, 1]);
            testCase.verifyError(@() HERA.stats.aggregate_tasks({t_one_m, t_ok2}, 'Quiet', true, 'Lang', lang), ...
                'HERA:MultiTask:InsufficientModels');

            t_dup = t_ok; t_dup.method_names = {'A', 'A', 'C'};
            testCase.verifyError(@() HERA.stats.aggregate_tasks({t_dup, t_ok2}, 'Quiet', true, 'Lang', lang), ...
                'HERA:MultiTask:DuplicateMethodNames');

            % Missing model under strict mode
            t_miss = make_task('T2', {'A', 'B', 'D'}, [1; 2; 3], repmat([1; 2; 3], 1, 10), {triu(true(3), 1)}, 'M1', 20);
            testCase.verifyError(@() HERA.stats.aggregate_tasks({t_ok, t_miss}, 'MissingModels', 'strict', 'Quiet', true, 'Lang', lang), ...
                'HERA:MultiTask:MissingModels');

            % Disjoint models under common_subset (< 2 common models)
            t_disj = make_task('T2', {'A', 'X', 'Y'}, [1; 2; 3], repmat([1; 2; 3], 1, 10), {triu(true(3), 1)}, 'M1', 20);
            testCase.verifyError(@() HERA.stats.aggregate_tasks({t_ok, t_disj}, 'MissingModels', 'common_subset', 'Quiet', true, 'Lang', lang), ...
                'HERA:MultiTask:InsufficientModels');

            % Invalid ranks: NaN, Inf, complex, out-of-range, empty B_t
            t_nan = t_ok; t_nan.weak_rank = [1; NaN; 3];
            testCase.verifyError(@() HERA.stats.aggregate_tasks({t_nan, t_ok2}, 'Quiet', true, 'Lang', lang), ...
                'HERA:MultiTask:InvalidRanks');
            t_cplx = t_ok; t_cplx.weak_rank = [1; 2 + 1i; 3];
            testCase.verifyError(@() HERA.stats.aggregate_tasks({t_cplx, t_ok2}, 'Quiet', true, 'Lang', lang), ...
                'HERA:MultiTask:InvalidRanks');
            t_oob = t_ok; t_oob.weak_rank = [1; 2; 4];
            testCase.verifyError(@() HERA.stats.aggregate_tasks({t_oob, t_ok2}, 'Quiet', true, 'Lang', lang), ...
                'HERA:MultiTask:InvalidRanks');
            t_badb = t_ok; t_badb.final_bootstrap_weak_ranks = [1; 2; NaN];
            testCase.verifyError(@() HERA.stats.aggregate_tasks({t_badb, t_ok2}, 'Quiet', true, 'Lang', lang), ...
                'HERA:MultiTask:InvalidBootRanks');
            t_emptyb = t_ok; t_emptyb.final_bootstrap_ranks = zeros(3, 0);
            testCase.verifyError(@() HERA.stats.aggregate_tasks({t_emptyb, t_ok2}, 'RankSource', 'raw', 'Quiet', true, 'Lang', lang), ...
                'HERA:MultiTask:InvalidBootRanks');

            %% 2. Defaults, Unwrapping, Task-Name Sanitization & ConfigValidator
            defs = HERA.default();
            testCase.verifyTrue(isfield(defs, 'multitask'));
            mt_def = defs.multitask;
            testCase.verifyEqual(mt_def.mode, 'additive');
            testCase.verifyEqual(mt_def.B_agg, 10000);
            testCase.verifyEqual(mt_def.task_defaults.manual_B_thr, 2000);
            testCase.verifyEqual(mt_def.task_defaults.manual_B_ci, 2000);
            testCase.verifyEqual(mt_def.task_defaults.manual_B_rank, 1000);

            % Unwrap wrapped & flat payloads; reject invalid payload
            u1 = Utils.unwrap_multitask_struct(struct('multitaskConfig', struct('mode', 'soft_veto')), lang);
            testCase.verifyEqual(u1.mode, 'soft_veto');
            u2 = Utils.unwrap_multitask_struct(struct('multitask', struct('mode', 'additive')), lang);
            testCase.verifyEqual(u2.mode, 'additive');
            testCase.verifyError(@() Utils.unwrap_multitask_struct([struct('a', 1), struct('a', 2)], lang), ...
                'HERA:MultiTask:InvalidConfig');

            % Sanitize colliding, path-traversal, Windows-reserved, and case-colliding task names
            [disp_n, safe_ids] = ConfigValidator.sanitize_task_names({'../Liver/Scan', 'Liver', 'liver', 'CON', '   ', 'Liver'});
            testCase.verifyEqual(numel(unique(lower(safe_ids))), 6, ...
                'Sanitized safe folder IDs must be strictly case-insensitively unique');
            testCase.verifyFalse(any(contains(safe_ids, {'/', '\', '..'})));
            testCase.verifyTrue(startsWith(safe_ids{4}, 'Task_'));
            testCase.verifyEqual(disp_n{5}, 'Task_5');
            testCase.verifyTrue(endsWith(safe_ids{3}, '_2'));

            % validate_multitask_config accepts valid config & rejects invalid domains/booleans
            [ok_v, ~, norm_c] = ConfigValidator.validate_multitask_config(mt_def, mt_def, lang);
            testCase.verifyTrue(ok_v);
            testCase.verifyEqual(norm_c.mode, 'additive');

            bad_fields = { ...
                struct('f', 'mode', 'v', 'weighted'); ...
                struct('f', 'rank_source', 'v', 'invalid'); ...
                struct('f', 'missing_models', 'v', 'impute'); ...
                struct('f', 'scheduling_mode', 'v', 'gpu'); ...
                struct('f', 'B_agg', 'v', 50); ...
                struct('f', 'ci_level', 'v', 1.0); ...
                struct('f', 'collapse_rank_drop', 'v', 0); ...
                struct('f', 'low_resolution_threshold', 'v', -0.1); ...
                struct('f', 'min_task_B_warning', 'v', 0); ...
                struct('f', 'large_T_notice_threshold', 'v', 1); ...
                struct('f', 'seed', 'v', -1); ...
                struct('f', 'task_seed_stride', 'v', 0); ...
                struct('f', 'rng_chunk_size', 'v', 0); ...
                struct('f', 'num_workers', 'v', 0); ...
                struct('f', 'plot_theme', 'v', 'neon'); ...
                struct('f', 'reproducible', 'v', 'maybe'); ...
                struct('f', 'task_defaults', 'v', 'bad')};
            for k = 1:numel(bad_fields)
                c = mt_def;
                c.(bad_fields{k}.f) = bad_fields{k}.v;
                [ok_b, err_b, ~] = ConfigValidator.validate_multitask_config(c, mt_def, lang);
                testCase.verifyFalse(ok_b, sprintf('Invalid multitask.%s must be rejected', bad_fields{k}.f));
                testCase.verifyNotEmpty(err_b);
            end

            %% 3. Zero-Recompute Loader (load_multitask_inputs) jsondecode Shapes & Fail-Fast Guards
            tmp_ld = tempname;
            mkdir(tmp_ld);
            clean_ld = onCleanup(@() rmdir(tmp_ld, 's'));

            % Task A: direct data_*.json with M=1 2D all_sig_matrices & B_t = 1 bootstrap vector
            W_m1 = [false, true, true; false, false, false; false, false, false];
            j_m1 = struct( ...
                'dataset_names', {{'A', 'B', 'C'}}, ...
                'config', struct('ranking_mode', 'M1'), ...
                'meta', struct('n_subjects', 15), ...
                'stats_calcs', struct('all_sig_matrices', W_m1), ...
                'results', struct( ...
                    'final_rank', [1; 2; 3], ...
                    'weak_rank', [1; 2.5; 2.5], ...
                    'final_bootstrap_ranks', [1; 2; 3], ...
                    'final_bootstrap_weak_ranks', [1; 2.5; 2.5]));
            dir_a = fullfile(tmp_ld, 'DirectTaskA');
            mkdir(dir_a);
            p_m1 = fullfile(dir_a, 'data_20261230_100000.json');
            writelines(string(jsonencode(j_m1)), p_m1);

            % Task B: parent folder -> Ranking_*/Output/data_*.json with M=3 == N=3 [M x N x N] dim-1 slicing
            W1 = [false, true, false; false, false, false; false, false, false];
            W2 = [false, false, true; false, false, false; false, false, false];
            W3 = [false, false, false; false, false, true; false, false, false];
            parent_b = fullfile(tmp_ld, 'ParentTaskB');
            out_b = fullfile(parent_b, 'Ranking_20261230_120000', 'Output');
            mkdir(out_b);
            j_m3 = struct( ...
                'dataset_names', {{'A', 'B', 'C'}}, ...
                'config', struct('ranking_mode', 'M1_M2_M3'), ...
                'meta', struct('n_subjects', 25), ...
                'stats_calcs', struct('all_sig_matrices', {{W1, W2, W3}}), ...
                'results', struct( ...
                    'final_rank', [1; 2; 3], ...
                    'weak_rank', [1; 2; 3], ...
                    'final_bootstrap_ranks', [1, 1; 2, 2; 3, 3], ...
                    'final_bootstrap_weak_ranks', [1, 1; 2, 2; 3, 3]));
            writelines(string(jsonencode(j_m3)), fullfile(out_b, 'data_20261230_120000.json'));

            % Task C: in-memory struct with dataset_names, 2D sig matrix, config & meta (legacy raw)
            in_mem_c = struct( ...
                'task_name', 'MemTaskC', ...
                'dataset_names', {{'A', 'B', 'C'}}, ...
                'final_rank', [1; 2; 3], ...
                'final_bootstrap_ranks', [1, 2; 2, 1; 3, 3], ...
                'all_sig_matrices', W_m1, ...
                'config', struct('ranking_mode', 'M1'), ...
                'meta', struct('n_subjects', 18));

            [load_txt, loaded, linfo] = HERA.test.TestHelper.captureOutput( ...
                @() HERA.run.load_multitask_inputs({p_m1, parent_b, in_mem_c}, lang, false));
            testCase.verifyTrue(contains(load_txt, 'DirectTaskA'));
            testCase.verifyTrue(contains(load_txt, 'ParentTaskB'));
            testCase.verifyTrue(contains(load_txt, 'MemTaskC'));
            testCase.verifyEqual(linfo.num_loaded, 3);
            testCase.verifyEqual(linfo.legacy_raw_tasks, {'MemTaskC'});
            testCase.verifyEqual(size(loaded{1}.final_bootstrap_weak_ranks), [3, 1], ...
                'B_t = 1 JSON vector must normalize to [N x 1] matrix');
            testCase.verifyEqual(numel(loaded{1}.all_sig_matrices), 1);
            testCase.verifyEqual(loaded{1}.all_sig_matrices{1}, W_m1);
            testCase.verifyEqual(numel(loaded{2}.all_sig_matrices), 3, ...
                'jsondecode [M x N x N] with M == N == 3 must slice metric index on dim 1');
            testCase.verifyEqual(loaded{2}.all_sig_matrices{1}, W1);
            testCase.verifyEqual(loaded{2}.all_sig_matrices{2}, W2);
            testCase.verifyEqual(loaded{2}.all_sig_matrices{3}, W3);
            testCase.verifyEqual(loaded{3}.all_sig_matrices{1}, W_m1);
            testCase.verifyEqual(loaded{3}.n_subjects, 18);

            % Direct kernel call with raw jsondecode [M x N x N] cube (M == N == 3) disambiguates dim 1 via zero-diagonal check
            dec_m3 = jsondecode(fileread(fullfile(out_b, 'data_20261230_120000.json')));
            tk_cube = struct('name', 'CubeTask', 'method_names', {{'A', 'B', 'C'}}, ...
                'weak_rank', [1; 2; 3], 'final_bootstrap_weak_ranks', [1, 1; 2, 2; 3, 3], ...
                'all_sig_matrices', dec_m3.stats_calcs.all_sig_matrices);
            res_cube = HERA.stats.aggregate_tasks({tk_cube, loaded{1}}, 'B_agg', 100, 'Quiet', true, 'Lang', lang);
            testCase.verifyEqual(res_cube.tasks(1).Resolution_Source, 'hera_wins');
            testCase.verifyEqual(res_cube.tasks(1).Resolution_Rate, 1.0, 'AbsTol', 1e-12);

            % Loader fail-fast errors: missing path, folder without data_*.json, invalid JSON, <2 tasks, bad container
            empty_dir = fullfile(tmp_ld, 'EmptyDir');
            mkdir(empty_dir);
            bad_json = fullfile(tmp_ld, 'bad.json');
            writelines("{not valid json", bad_json);

            testCase.verifyError(@() HERA.run.load_multitask_inputs(42, lang, true), 'HERA:MultiTask:InvalidInput');
            testCase.verifyError(@() HERA.run.load_multitask_inputs({p_m1}, lang, true), 'HERA:MultiTask:InsufficientTasks');
            testCase.verifyError(@() HERA.run.load_multitask_inputs({fullfile(tmp_ld, 'no_such'), p_m1}, lang, true), ...
                'HERA:MultiTask:ResultPathNotFound');
            testCase.verifyError(@() HERA.run.load_multitask_inputs({empty_dir, p_m1}, lang, true), ...
                'HERA:MultiTask:DataJsonNotFound');
            testCase.verifyError(@() HERA.run.load_multitask_inputs({bad_json, p_m1}, lang, true), ...
                'HERA:MultiTask:InvalidDataJson');
            clear clean_ld;
        end

    end
end

function tk = make_task(name, method_names, ranks, boot_ranks, sig_mats, ranking_mode, n_subj)
% MAKE_TASK - Builds a standardized synthetic task struct for kernel axiom tests.
%
% Inputs:
%   name         - (char) Task display name.
%   method_names - {1 x N} cellstr of candidate model labels.
%   ranks        - [N x 1] double point ranks (assigned to both final_rank and weak_rank).
%   boot_ranks   - [N x B_t] double bootstrap rank matrix.
%   sig_mats     - {1 x M} cell array of [N x N] logical HERA win matrices (or {}).
%   ranking_mode - (char) Single-task ranking mode label (e.g., 'M1').
%   n_subj       - (double) Cohort sample size n_t.
%
% Outputs:
%   tk           - (struct) Synthetic task struct consumable by HERA.stats.aggregate_tasks.
    tk = struct( ...
        'name', name, ...
        'method_names', {method_names}, ...
        'final_rank', ranks(:), ...
        'weak_rank', ranks(:), ...
        'final_bootstrap_ranks', boot_ranks, ...
        'final_bootstrap_weak_ranks', boot_ranks, ...
        'all_sig_matrices', {sig_mats}, ...
        'ranking_mode', ranking_mode, ...
        'n_subjects', n_subj);
end

function W = make_win_from_order(ord)
% MAKE_WIN_FROM_ORDER - Builds a strict transitive win matrix matching ord (Rank 1..N).
%
% Inputs:
%   ord - [1 x N] permutation of 1..N ordered from best (Rank 1) to worst (Rank N).
%
% Outputs:
%   W   - [N x N] logical win matrix where W(ord(i), ord(j)) == true for all i < j.
    N = numel(ord);
    W = false(N);
    for i = 1:(N - 1)
        for j = (i + 1):N
            W(ord(i), ord(j)) = true;
        end
    end
end

function tk_p = permute_task(tk, perm)
% PERMUTE_TASK - Permutes model column order of a synthetic task struct synchronously.
%
% Inputs:
%   tk   - (struct) Synthetic task struct created by make_task.
%   perm - [1 x N] permutation vector applied across names, ranks, bootstrap rows, and win matrices.
%
% Outputs:
%   tk_p - (struct) Column-permuted task struct verifying exact column-order invariance.
    tk_p = tk;
    tk_p.method_names = tk.method_names(perm);
    tk_p.final_rank = tk.final_rank(perm);
    tk_p.weak_rank = tk.weak_rank(perm);
    tk_p.final_bootstrap_ranks = tk.final_bootstrap_ranks(perm, :);
    tk_p.final_bootstrap_weak_ranks = tk.final_bootstrap_weak_ranks(perm, :);
    for m = 1:numel(tk.all_sig_matrices)
        tk_p.all_sig_matrices{m} = tk.all_sig_matrices{m}(perm, perm);
    end
end
