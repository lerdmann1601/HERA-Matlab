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

            %% 1. Default Configuration Baseline
            [N, modes, sc, params, refs, limits, cfg_base, colors] = HERA.test.TestHelper.runQuiet(@() config(5));
            testCase.verifyEqual(N, 6);
            testCase.verifyEqual(modes, {'Relaxed', 'Default', 'Strict'});
            testCase.verifyEqual(numel(sc), 8);
            testCase.verifyEqual(size(colors), [3, 3]);
            testCase.verifyTrue(isfield(params, 'thr') && isfield(params, 'bca') && isfield(params, 'rnk'));
            testCase.verifyEqual(refs.thr, 30000);
            testCase.verifyEqual(refs.bca, 50000);
            testCase.verifyEqual(refs.rnk, 10000);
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

            %% 3. Shortcut num_scenarios, Advisory N=2 Warning & Top-Level Fallbacks
            cu_short = struct('N', 2, 'num_scenarios', 2, 'target_memory', 300, 'num_workers', 0); % num_workers=0 falls back to auto
            [out_n2, N3, ~, sc3, ~, ~, ~, cfg3] = HERA.test.TestHelper.captureOutput(@() config(2, cu_short));
            testCase.verifyEqual(N3, 2);
            testCase.verifyTrue(contains(out_n2, 'Warning: N = 2'), 'Valid N = 2 must emit advisory recommendation warning');
            testCase.verifyEqual(numel(sc3), 2);
            testCase.verifyEqual(cfg3.system.target_memory, 300);
            testCase.verifyEqual(cfg3.num_workers, 'auto');
        end

        function test_convergence_config_fail_fast_guards(testCase)
            % Case: Convergence Analysis Fail-Fast Invalid Config Guards
            % Description: Verifies N=1 throws immediately without printing an advisory
            %              warning and validates all 11 HERA:Analysis:InvalidConfig guards.

            import HERA.analysis.convergence.config

            % Invalid N=1 must error immediately without printing an advisory warning beforehand
            n1_out = evalc('try, config(2, struct(''N'', 1)); catch, end');
            testCase.verifyFalse(contains(n1_out, 'Warning:'), 'Invalid N = 1 must error immediately without advisory warning');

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
        end

    end
end
