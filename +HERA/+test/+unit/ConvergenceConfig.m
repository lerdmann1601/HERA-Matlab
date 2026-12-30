classdef ConvergenceConfig
    % CONVERGENCECONFIG - Unit Test Cases for Convergence Analysis Configuration
    %
    % Description:
    %   Provides modular unit tests for +HERA/+analysis/+convergence/config.m
    %   covering default baselines, custom JSON overrides (scenarios, modes, refs,
    %   memory, workers), advisory warnings, and fail-fast invalid config guards.
    %   Invoked by the master orchestrator +HERA/+test/UnitTests.m.
    %
    % Scope:
    %   - Default configuration structure & baseline values
    %   - Valid overrides (selected_scenarios, Null/Skewed/Likert/Bimodal, modes, methods, refs)
    %   - Shortcut num_scenarios, N=2 advisory warning, and num_workers=0 fallback
    %   - Fail-fast InvalidConfig rejections (including N=1 direct error without advisory warning)
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_convergence_config_defaults_and_overrides(testCase)
            % Case: Convergence Analysis Default Baseline & Valid Custom Overrides
            % Description: Verifies defaults and rich custom overrides across scenarios,
            %              modes, methods, refs, system.target_memory, and num_workers.

            import HERA.analysis.convergence.config

            %% 1. Default Configuration Baseline (structural/domain invariants, not hardcoded constants)
            [N, modes, sc, params, refs, limits, cfg_base, colors] = HERA.test.TestHelper.runQuiet(@() config(5));
            testCase.verifyGreaterThanOrEqual(N, 2);
            testCase.verifyNotEmpty(modes);
            testCase.verifyNotEmpty(sc);
            testCase.verifyEqual(size(colors), [numel(modes), 3]);
            testCase.verifyTrue(isfield(params, 'thr') && isfield(params, 'bca') && isfield(params, 'rnk'));
            testCase.verifyTrue(isfinite(refs.thr) && refs.thr > 0);
            testCase.verifyTrue(isfinite(refs.bca) && refs.bca > 0);
            testCase.verifyTrue(isfinite(refs.rnk) && refs.rnk > 0);
            testCase.verifyGreaterThan(limits.bca, 0);
            testCase.verifyEqual(cfg_base.num_workers, 'auto');

            %% 2. Rich Valid Override (Selected Scenarios/Modes/Methods, Null Step, Memory, Workers)
            cu = struct();
            cu.N = 4;
            cu.selected_scenarios = [1, 4, 5, 6];
            cu.selected_modes = {'Relaxed', 'Strict'};
            cu.selected_methods = {'thr', 'rnk'};
            cu.scenarios = [ ...
                struct('name', '', 'n', 15, 'Dist', 'Null', 'Base', 5, 'Step', []), ...
                struct('name', 'SkewCustom', 'n', 20, 'Dist', 'Skewed', 'Base', 2, 'Step', 0.2), ...
                struct('name', 'LikertCustom', 'n', 20, 'Dist', 'Likert', 'Base', 3, 'Step', []), ...
                struct('name', 'BimodalCustom', 'n', 4, 'Dist', 'Bimodal', 'Base', 10, 'Step', 1.0)]; % n=4 clamps to 5
            cu.refs = struct('thr', 120, 'bca', 150, 'rnk', 80);
            cu.system = struct('target_memory', 256, 'num_workers', 2);
            cu.simulation_seed = 999;
            cu.bootstrap_seed_offset = 1234;
            cu.scenario_seed_offset = 20000;
            cu.reference_seed_offset = 6000;
            cu.reference_step_offset = 500;
            cu.modes.Relaxed.thr = struct('n', 3, 'sm', 2, 'st', 2, 'tol', 0.05, 'start', 20, 'step', 20, 'end', 80);
            cu.modes.Strict.rnk = struct('n', 3, 'sm', 2, 'st', 2, 'tol', 0.05, 'start', 20, 'step', 20, 'end', 60);

            [N2, modes2, sc2, params2, refs2, limits2, cfg2, col2] = HERA.test.TestHelper.runQuiet(@() config(2, cu));
            testCase.verifyEqual(N2, 4);
            testCase.verifyEqual(modes2, {'Relaxed', 'Strict'});
            testCase.verifyEqual(numel(sc2), 4);
            testCase.verifyEqual(sc2(1).name, 'n = 15', 'Empty scenario name must auto-generate "n = <val>"');
            testCase.verifyTrue(isnan(sc2(1).Step), 'Empty JSON-null Step must become NaN');
            testCase.verifyEqual(sc2(4).n, 5, 'Scenario n < 5 must clamp safely to 5');
            testCase.verifyTrue(isfield(params2, 'thr') && ~isfield(params2, 'bca') && isfield(params2, 'rnk'));
            testCase.verifyTrue(isnan(limits2.bca), 'Unselected method limit must be NaN');
            testCase.verifyEqual(refs2.thr, 120);
            testCase.verifyEqual(cfg2.system.target_memory, 256);
            testCase.verifyEqual(cfg2.num_workers, 2);
            testCase.verifyEqual(size(col2), [2, 3]);

            %% 3. Shortcut num_scenarios, Valid N=2 Boundary & Top-Level Fallbacks
            cu_short = struct('N', 2, 'num_scenarios', 2, 'target_memory', 300, 'num_workers', 0); % num_workers=0 falls back to auto
            [N3, ~, sc3, ~, ~, ~, cfg3] = HERA.test.TestHelper.runQuiet(@() config(2, cu_short));
            testCase.verifyEqual(N3, 2);
            testCase.verifyEqual(numel(sc3), 2);
            testCase.verifyEqual(cfg3.system.target_memory, 300);
            testCase.verifyEqual(cfg3.num_workers, 'auto');

            %% 4. Heterogeneous cell-array scenarios (as decoded by jsondecode) & unequal-sim calc_pooled_csv
            cu_cell = struct('selected_scenarios', [1, 4], 'scenarios', {{ ...
                struct('id', 1, 'n', 18), ...
                struct('id', 4, 'n', 22, 'Dist', 'Skewed', 'Base', 1.5)}});
            [~, ~, sc_cell] = HERA.test.TestHelper.runQuiet(@() config(2, cu_cell));
            testCase.verifyEqual(numel(sc_cell), 2);
            testCase.verifyEqual([sc_cell.n], [18, 22]);

            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            r_un = repmat(struct('thr', struct('err', [], 'cost', [], 'fail', []), ...
                'bca', struct('err', [], 'cost', [], 'fail', []), ...
                'rnk', struct('err', [], 'cost', [], 'fail', [])), 1, 2);
            r_un(1).thr = struct('err', [0.1; 0.2], 'cost', [100; 100], 'fail', [false; true]);
            r_un(2).thr = struct('err', [0.3; 0.4; 0.5; 0.6], 'cost', [200; 200; 200; 200], 'fail', [false; false; false; true]);
            HERA.analysis.convergence.calc_pooled_csv(r_un, {'Default'}, fixture.Folder, 'Unequal');
            T_pool = readtable(fullfile(fixture.Folder, 'Pooled_Results_Unequal.csv'), 'VariableNamingRule', 'preserve');
            testCase.verifyEqual(T_pool.Failure_Rate_Percent, round(2 / 6 * 100, 1), 'AbsTol', 1e-9);

            %% 5. High n_sims collision-free seed spacing & plot palette/safe-name collision safety
            [~, ~, ~, ~, ~, ~, cfg_hi] = HERA.test.TestHelper.runQuiet(@() config(2001));
            testCase.verifyGreaterThan(cfg_hi.reference_step_offset, 2001, ...
                'reference_step_offset must exceed n_sims_per_cond to prevent cross-reference seed collisions');
            testCase.verifyGreaterThanOrEqual(cfg_hi.scenario_seed_offset, ...
                2001 + cfg_hi.reference_seed_offset + 4 * cfg_hi.reference_step_offset, ...
                'scenario_seed_offset must stay disjoint from all reference simulation seeds');

            % Colliding sanitized scenario names & 2 custom modes must render without overwrite or CData mismatch
            res_p = repmat(struct('name', '', 'safe_name', '', ...
                'thr', struct('err', [0.01, 0.02; 0.015, 0.025], 'cost', [100, 120; 100, 120], 'fail', [false, false; false, true]), ...
                'bca', struct('err', [], 'cost', [], 'fail', []), ...
                'rnk', struct('err', [], 'cost', [], 'fail', [])), 1, 2);
            res_p(1).name = 'n = 10';
            res_p(2).name = 'n / 10';
            HERA.test.TestHelper.runQuiet(@() HERA.analysis.convergence.plot( ...
                'scientific_reports', res_p, {'CustomA', 'CustomB'}, struct(), ...
                struct('thr', 500, 'bca', NaN, 'rnk', NaN), struct('thr', 200, 'bca', NaN, 'rnk', NaN), ...
                struct(), fixture.Folder, 'TestConv', '20260101_000000'));
            conv_gfx = fullfile(fixture.Folder, 'TestConv_20260101_000000', 'Graphics');
            testCase.verifyTrue(isfile(fullfile(conv_gfx, 'n_10_Thresholds_20260101_000000.png')));
            testCase.verifyTrue(isfile(fullfile(conv_gfx, 'n_10_2_Thresholds_20260101_000000.png')));
        end

        function test_convergence_config_fail_fast_guards(testCase)
            % Case: Convergence Analysis Fail-Fast Invalid Config Guards
            % Description: Validates all 11 HERA:Analysis:InvalidConfig guards cleanly.

            import HERA.analysis.convergence.config

            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() config(2, struct('N', 1))), 'HERA:Analysis:InvalidConfig');
            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() config(2, struct('N', NaN))), 'HERA:Analysis:InvalidConfig');
            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() config(2, struct('N', 'bad'))), 'HERA:Analysis:InvalidConfig');
            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() config(2, struct('selected_modes', {{'Unknown'}}))), 'HERA:Analysis:InvalidConfig');
            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() config(2, struct('selected_methods', {{'bad'}}))), 'HERA:Analysis:InvalidConfig');
            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() config(2, struct('selected_scenarios', [0, 99]))), 'HERA:Analysis:InvalidConfig');
            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() config(2, struct('num_scenarios', 99))), 'HERA:Analysis:InvalidConfig');
            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() config(2, struct('target_memory', -10))), 'HERA:Analysis:InvalidConfig');

            cu_bad_range = struct();
            cu_bad_range.modes.Relaxed.thr = struct('start', 100, 'end', 100);
            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() config(2, cu_bad_range)), 'HERA:Analysis:InvalidConfig');

            cu_bad_step = struct();
            cu_bad_step.modes.Relaxed.thr = struct('step', 0);
            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() config(2, cu_bad_step)), 'HERA:Analysis:InvalidConfig');

            cu_bad_tol = struct();
            cu_bad_tol.modes.Relaxed.thr = struct('tol', -0.01);
            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() config(2, cu_bad_tol)), 'HERA:Analysis:InvalidConfig');

            cu_bad_start = struct();
            cu_bad_start.modes.Relaxed.thr = struct('start', 0);
            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() config(2, cu_bad_start)), 'HERA:Analysis:InvalidConfig');

            cu_bad_sm = struct();
            cu_bad_sm.modes.Relaxed.thr = struct('sm', 0);
            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() config(2, cu_bad_sm)), 'HERA:Analysis:InvalidConfig');

            cu_bad_nan = struct();
            cu_bad_nan.modes.Relaxed.thr = struct('n', NaN);
            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() config(2, cu_bad_nan)), 'HERA:Analysis:InvalidConfig');

            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() config(2, struct('selected_modes', {{}}))), 'HERA:Analysis:InvalidConfig');
            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() config(2, struct('selected_scenarios', [1, 1]))), 'HERA:Analysis:InvalidConfig');
            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() config(2, struct('selected_scenarios', 1, 'scenarios', struct('Dist', 'Bogus')))), 'HERA:Analysis:InvalidConfig');

            % JSON n_sims_per_cond = 0 must preserve HERA:Convergence:InvalidSimCount (not wrap into ConfigReadError)
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            bad_conv_json = fullfile(fixture.Folder, 'bad_sims.json');
            writelines(string(jsonencode(struct('n_sims_per_cond', 0))), bad_conv_json);
            testCase.verifyError(@() HERA.test.TestHelper.runQuietPreserveDiary( ...
                @() HERA.analysis.convergence_analysis(bad_conv_json)), ...
                'HERA:Convergence:InvalidSimCount');
        end

    end
end
