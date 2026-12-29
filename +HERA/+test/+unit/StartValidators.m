classdef StartValidators
    % STARTVALIDATORS - Unit Test Cases for HERA.start Input Validation & CLI Exit Logic
    %
    % Description:
    %   Provides modular unit tests for +HERA/+start/ConfigValidator.m and
    %   exit-command handling in +HERA/+start/UserInterface.m.
    %   Invoked by the master orchestrator +HERA/+test/UnitTests.m.
    %
    % Scope:
    %   - Action, Boolean, Theme, File-Type, Folder-Content & Exit Command Contracts
    %   - Numeric, Worker-Count, Bootstrap-Method, Optional Threshold & B_end Guards
    %   - Metric Count/Order (incl. eval injection), 2-/3-Metric Ranking Modes & Permutations
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_action_boolean_theme_and_io_validators(testCase, lang)
            % Case: Action, Save, Yes/No, File-Type, Folder-Content, Theme & Exit Validators
            % Description: Verifies case-insensitive defaults, invalid-token rejections,
            %              folder checks, all 4 plot themes, and HERA:UserExit interception.

            import HERA.start.ConfigValidator
            import HERA.start.UserInterface

            % 1. Main action
            [ok, ~, val] = ConfigValidator.validate_main_action(' s ', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 's');
            [ok, ~, val] = ConfigValidator.validate_main_action('M', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 'm');
            [ok, ~, val] = ConfigValidator.validate_main_action('', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 's');
            [ok, err, ~] = ConfigValidator.validate_main_action('x', lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);

            % 2. Final action & save choice
            [ok, ~, val] = ConfigValidator.validate_final_action('', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, lang.general.start_char);
            [ok, ~, val] = ConfigValidator.validate_final_action(upper(lang.general.abort_char), lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, lang.general.abort_char);
            [ok, err, ~] = ConfigValidator.validate_final_action('invalid', lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);

            [ok, ~, val] = ConfigValidator.validate_save_choice('', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, lang.general.no_char);
            [ok, ~, val] = ConfigValidator.validate_save_choice(lang.general.yes_char, lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, lang.general.yes_char);
            [ok, err, ~] = ConfigValidator.validate_save_choice('z', lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);

            % 3. Yes/No parsing
            [ok, ~, val] = ConfigValidator.validate_yes_no(' y ', true, lang);
            testCase.verifyTrue(ok); testCase.verifyTrue(val);
            [ok, ~, val] = ConfigValidator.validate_yes_no('n', true, lang);
            testCase.verifyTrue(ok); testCase.verifyFalse(val);
            [ok, ~, val] = ConfigValidator.validate_yes_no('', false, lang);
            testCase.verifyTrue(ok); testCase.verifyFalse(val);
            [ok, err, ~] = ConfigValidator.validate_yes_no('maybe', true, lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);

            % 4. File type & folder content validation
            [ok, ~, val] = ConfigValidator.validate_file_type('', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, '.csv');
            [ok, ~, val] = ConfigValidator.validate_file_type(lang.general.excel_char, lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, '.xlsx');
            [ok, err, ~] = ConfigValidator.validate_file_type('txt', lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);

            [ok, err, ~] = ConfigValidator.validate_folder_content(0, '.csv', lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tmp_dir = fixture.Folder;
            [ok, err, ~] = ConfigValidator.validate_folder_content(tmp_dir, '.csv', lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);
            writelines("Subject_ID,A,B", fullfile(tmp_dir, 'M1.csv'));
            [ok, ~, files] = ConfigValidator.validate_folder_content(tmp_dir, '.csv', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(numel(files), 1);

            % 5. Theme choice (all 4 themes + invalid)
            [ok, ~, val] = ConfigValidator.validate_theme_choice('', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 'light');
            [ok, ~, val] = ConfigValidator.validate_theme_choice('dark', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 'dark');
            [ok, ~, val] = ConfigValidator.validate_theme_choice('colourblind_light', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 'colourblind light');
            [ok, ~, val] = ConfigValidator.validate_theme_choice('colourblind dark', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 'colourblind dark');
            [ok, err, ~] = ConfigValidator.validate_theme_choice('neon', lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);

            % 6. CLI exit command interception
            testCase.verifyError(@() UserInterface.check_exit_command('q', lang), 'HERA:UserExit');
            testCase.verifyError(@() UserInterface.check_exit_command('exit', lang), 'HERA:UserExit');
            testCase.verifyError(@() UserInterface.check_exit_command('QUIT', lang), 'HERA:UserExit');
            UserInterface.check_exit_command('y', lang);
            UserInterface.check_exit_command('123', lang);
            UserInterface.check_exit_command('', lang);
        end

        function test_numeric_worker_and_threshold_validators(testCase, lang)
            % Case: Numeric, Worker-Count, Bootstrap-Method, Optional Threshold & B_end Validators
            % Description: Verifies safe numeric parsing (rejecting Inf/negative/non-integer),
            %              worker counts, allow_fixed gating, NaN sentinels, and B_end > B_start.

            import HERA.start.ConfigValidator

            % 1. Numeric validator
            [ok, ~, val] = ConfigValidator.validate_numeric('10', 5, true, lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 10);
            [ok, ~, val] = ConfigValidator.validate_numeric('0.05', 0.1, false, lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 0.05);
            [ok, ~, val] = ConfigValidator.validate_numeric('', 42, true, lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 42);
            [ok, err, ~] = ConfigValidator.validate_numeric('10.5', 5, true, lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);
            [ok, err, ~] = ConfigValidator.validate_numeric('abc', 5, true, lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);
            [ok, err, ~] = ConfigValidator.validate_numeric('-1', 5, false, lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);
            [ok, ~, ~] = ConfigValidator.validate_numeric('Inf', 10, true, lang);
            testCase.verifyFalse(ok, 'Inf must be rejected by validate_numeric');
            [ok, ~, ~] = ConfigValidator.validate_numeric('1+1i', 10, true, lang);
            testCase.verifyFalse(ok, 'Complex input must be rejected by validate_numeric');
            [ok, ~, ~] = ConfigValidator.validate_numeric('1.0', 0.95, false, lang, 0, 1, true, true);
            testCase.verifyFalse(ok, 'ci_level upper bound 1.0 must be rejected');
            [ok, ~, ~] = ConfigValidator.validate_numeric('0', 100, true, lang, 1, Inf);
            testCase.verifyFalse(ok, 'manual_B < 1 must be rejected');

            % 2. Worker count validator
            [ok, ~, val] = ConfigValidator.validate_worker_count('', 'auto', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 'auto');
            [ok, ~, val] = ConfigValidator.validate_worker_count('AUTO', 2, lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, lang.general.auto);
            [ok, ~, val] = ConfigValidator.validate_worker_count('4', 'auto', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 4);
            [ok, ~, ~] = ConfigValidator.validate_worker_count('0', 'auto', lang);
            testCase.verifyFalse(ok);
            [ok, ~, ~] = ConfigValidator.validate_worker_count('2.5', 'auto', lang);
            testCase.verifyFalse(ok);
            [ok, ~, ~] = ConfigValidator.validate_worker_count('1+1i', 'auto', lang);
            testCase.verifyFalse(ok);

            % 3. Bootstrap method (incl. allow_fixed gating)
            [ok, ~, val] = ConfigValidator.validate_bootstrap_method('', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, lang.general.robust_char);
            [ok, ~, val] = ConfigValidator.validate_bootstrap_method(lang.general.manual_char, lang, false);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, lang.general.manual_char);
            [ok, ~, ~] = ConfigValidator.validate_bootstrap_method(lang.general.fixed_char, lang, false);
            testCase.verifyFalse(ok, 'Fixed mode must be rejected when allow_fixed is false');
            [ok, ~, val] = ConfigValidator.validate_bootstrap_method(lang.general.fixed_char, lang, true);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, lang.general.fixed_char);
            [ok, err, ~] = ConfigValidator.validate_bootstrap_method('bogus', lang, true);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);

            % 4. Optional threshold & convergence B_end
            [ok, ~, val] = ConfigValidator.validate_optional_threshold('', 0, 1, lang);
            testCase.verifyTrue(ok); testCase.verifyTrue(isnan(val));
            [ok, ~, val] = ConfigValidator.validate_optional_threshold('auto', 0, Inf, lang);
            testCase.verifyTrue(ok); testCase.verifyTrue(isnan(val));
            [ok, ~, val] = ConfigValidator.validate_optional_threshold('0.25', 0, 1, lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 0.25);
            [ok, ~, ~] = ConfigValidator.validate_optional_threshold('1.5', 0, 1, lang);
            testCase.verifyFalse(ok);
            [ok, ~, ~] = ConfigValidator.validate_optional_threshold('-0.1', 0, Inf, lang);
            testCase.verifyFalse(ok);

            [ok, ~, val] = ConfigValidator.validate_convergence_b_end(500, 100, lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 500);
            [ok, err, ~] = ConfigValidator.validate_convergence_b_end(100, 100, lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);
        end

        function test_metric_mode_and_permutation_validators(testCase, lang)
            % Case: Metric Count, Metric Order, Ranking Mode & Permutation Choice Validators
            % Description: Verifies dynamic metric upper bounds, rejection of eval-like
            %              expressions and duplicate indices, and all 2-/3-metric ranking modes.

            import HERA.start.ConfigValidator

            % 1. Metric count
            testCase.verifyTrue(ConfigValidator.validate_metric_count('1', 3, lang));
            testCase.verifyTrue(ConfigValidator.validate_metric_count('2', 3, lang));
            testCase.verifyTrue(ConfigValidator.validate_metric_count('3', 3, lang));
            [ok, ~, val] = ConfigValidator.validate_metric_count('', 3, lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 3);
            [ok, ~, val] = ConfigValidator.validate_metric_count('2', 2, lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 2);
            [ok, err, ~] = ConfigValidator.validate_metric_count('4', 3, lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);
            [ok, err, ~] = ConfigValidator.validate_metric_count('3', 2, lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);

            % 2. Metric order (reject non-literal expressions like '1+1 2' and complex tokens)
            [ok, ~, ~] = ConfigValidator.validate_metric_order('1+1 2', 2, 3, lang);
            testCase.verifyFalse(ok, 'Non-literal expressions must be rejected');
            [ok, ~, ~] = ConfigValidator.validate_metric_order('1+1i 2', 2, 3, lang);
            testCase.verifyFalse(ok, 'Complex metric order tokens must be rejected');
            [ok, ~, val] = ConfigValidator.validate_metric_order('2 1 3', 3, 3, lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, [2, 1, 3]);

            % 2b. Prepare config validator guards (scalar char metric_names, directions, min_valid_metrics, output_file_type, quiet)
            prep_defs = HERA.default().prepare;
            prep_base = prep_defs;
            prep_base.folderPath = pwd;
            prep_base.fileType = '.csv';
            prep_base.metric_names = {'M1', 'M2'};
            prep_base.output_file_type = '.csv';
            prep_base.directions = {'high', 'low'};
            prep_base.min_valid_metrics = 1;
            prep_base.quiet = true;
            p_bad = prep_base; p_bad.metric_names = 'M1';
            [ok, ~] = ConfigValidator.validate_prepare_config(p_bad, prep_defs, lang);
            testCase.verifyFalse(ok, 'Scalar char metric_names must be rejected');
            p_bad = prep_base; p_bad.directions = {'bogus', 'down'};
            [ok, ~] = ConfigValidator.validate_prepare_config(p_bad, prep_defs, lang);
            testCase.verifyFalse(ok, 'Invalid directions must be rejected');
            p_bad = prep_base; p_bad.directions = {'', 'low'};
            [ok, ~] = ConfigValidator.validate_prepare_config(p_bad, prep_defs, lang);
            testCase.verifyFalse(ok, 'Empty direction token must be rejected');
            p_bad = prep_base; p_bad.min_valid_metrics = 99;
            [ok, ~] = ConfigValidator.validate_prepare_config(p_bad, prep_defs, lang);
            testCase.verifyFalse(ok, 'Out-of-range min_valid_metrics must be rejected');
            p_bad = prep_base; p_bad.output_file_type = '.txt';
            [ok, ~] = ConfigValidator.validate_prepare_config(p_bad, prep_defs, lang);
            testCase.verifyFalse(ok, 'Invalid output_file_type must be rejected');
            p_bad = prep_base; p_bad.quiet = 'maybe';
            [ok, ~] = ConfigValidator.validate_prepare_config(p_bad, prep_defs, lang);
            testCase.verifyFalse(ok, 'Invalid quiet flag must be rejected');

            % 3. 2-metric & 3-metric ranking modes
            [ok, ~, val] = ConfigValidator.validate_ranking_mode_2_metrics('', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 'M1_M2');
            [ok, ~, val] = ConfigValidator.validate_ranking_mode_2_metrics('2', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 'M1_M3A');
            [ok, ~, val] = ConfigValidator.validate_ranking_mode_2_metrics(' 3 ', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 'M1_M3B');
            [ok, ~, val] = ConfigValidator.validate_ranking_mode_2_metrics('4', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 'M1_POOLED');
            [ok, err, ~] = ConfigValidator.validate_ranking_mode_2_metrics('5', lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);

            [ok, ~, val] = ConfigValidator.validate_ranking_mode_3_metrics('', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 'M1_M2_M3');
            [ok, ~, val] = ConfigValidator.validate_ranking_mode_3_metrics(" 2 ", lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 'M1_M3B_M3B');
            [ok, ~, val] = ConfigValidator.validate_ranking_mode_3_metrics(' 3 ', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 'M1_POOLED');
            [ok, err, ~] = ConfigValidator.validate_ranking_mode_3_metrics('4', lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);

            % 4. Permutation choice (defaults, multi-index, duplicates, out-of-range)
            [ok, ~, val] = ConfigValidator.validate_permutation_choice('', 5, lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 'all');
            [ok, ~, val] = ConfigValidator.validate_permutation_choice(upper(lang.general.all), 5, lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 'all');
            [ok, ~, val] = ConfigValidator.validate_permutation_choice('1 3,5', 5, lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, [1, 3, 5]);
            [ok, ~, ~] = ConfigValidator.validate_permutation_choice('1 1', 5, lang);
            testCase.verifyFalse(ok, 'Duplicate permutation indices must be rejected');
            [ok, err, ~] = ConfigValidator.validate_permutation_choice('6', 5, lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);
        end

    end
end
