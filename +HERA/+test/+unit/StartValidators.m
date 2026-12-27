classdef StartValidators
    % STARTVALIDATORS - Unit Test Cases for HERA.start Input Validation & CLI Exit Logic
    %
    % Description:
    %   Provides modular unit tests for +HERA/+start/ConfigValidator.m and
    %   exit-command handling in +HERA/+start/UserInterface.m.
    %   Invoked by the master orchestrator +HERA/+test/UnitTests.m.
    %
    % Scope:
    %   - Main Action, Final Action, Save Choice & Theme Selection
    %   - Yes/No Boolean Parsing & Worker Count ('auto' vs positive integer)
    %   - Numeric Input Validation (Integer, Float, Ranges) & Convergence B_end Guard
    %   - File Type & Folder Content Validation (including cancel / empty folder)
    %   - Metric Count, Metric Order, Ranking Mode (2-metric: M1_M2, M1_M3A, M1_M3B, M1_POOLED; 3-metric: M1_M2_M3, M1_M3B_M3B, M1_POOLED) & Permutation Selection
    %   - Bootstrap Method & Optional Fixed Threshold Validation (bounded & non-negative)
    %   - CLI Exit Command Interception (HERA:UserExit)
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function validate_main_action(testCase, lang)
            % Case: Main Action Selection Validator
            % Description: Verifies case-insensitive parsing, invalid-token rejection, and default fallback.
            import HERA.start.ConfigValidator

            % Valid
            [isValid, ~, val] = ConfigValidator.validate_main_action('s', lang);
            testCase.verifyTrue(isValid);
            testCase.verifyEqual(val, 's');

            [isValid, ~, val] = ConfigValidator.validate_main_action('M', lang);
            testCase.verifyTrue(isValid);
            testCase.verifyEqual(val, 'm'); % Should normalize to lower

            % Invalid
            [isValid, err, ~] = ConfigValidator.validate_main_action('x', lang);
            testCase.verifyFalse(isValid);
            testCase.verifyNotEmpty(err);

            % Empty (Default)
            [isValid, ~, val] = ConfigValidator.validate_main_action('', lang);
            testCase.verifyTrue(isValid);
            testCase.verifyEqual(val, 's');
        end

        function validate_yes_no(testCase, lang)
            % Case: Yes/No Boolean Prompt Validator
            % Description: Verifies 'y'/'n' acceptance and rejection of ambiguous strings.
            import HERA.start.ConfigValidator

            % Standard yes
            [isValid, ~, val] = ConfigValidator.validate_yes_no('y', true, lang);
            testCase.verifyTrue(isValid);
            testCase.verifyTrue(val);

            % Standard no
            [isValid, ~, val] = ConfigValidator.validate_yes_no('n', true, lang);
            testCase.verifyTrue(isValid);
            testCase.verifyFalse(val);

            % Invalid
            [isValid, err, ~] = ConfigValidator.validate_yes_no('maybe', true, lang);
            testCase.verifyFalse(isValid);
            testCase.verifyNotEmpty(err);
        end

        function validate_numeric(testCase, lang)
            % Case: Numeric Prompt Validator
            % Description: Verifies integer/float parsing, type enforcement, and non-numeric rejection.
            import HERA.start.ConfigValidator

            % Valid Integer
            [isValid, ~, val] = ConfigValidator.validate_numeric('10', 5, true, lang);
            testCase.verifyTrue(isValid);
            testCase.verifyEqual(val, 10);

            % Invalid (Float when integer required)
            [isValid, err, ~] = ConfigValidator.validate_numeric('10.5', 5, true, lang);
            testCase.verifyFalse(isValid);
            testCase.verifyNotEmpty(err);

            % Valid Float
            [isValid, ~, val] = ConfigValidator.validate_numeric('0.05', 0.1, false, lang);
            testCase.verifyTrue(isValid);
            testCase.verifyEqual(val, 0.05);

            % Garbage
            [isValid, err, ~] = ConfigValidator.validate_numeric('abc', 5, true, lang);
            testCase.verifyFalse(isValid);
            testCase.verifyNotEmpty(err);
        end

        function validate_metric_count(testCase, lang)
            % Case: Metric Count Selection Validator
            % Description: Verifies accepted metric counts against dynamic upper bounds (max_metrics = 2, 3).
            import HERA.start.ConfigValidator

            % Valid: 1, 2, 3 with max_metrics = 3
            testCase.verifyTrue(ConfigValidator.validate_metric_count('1', 3, lang));
            testCase.verifyTrue(ConfigValidator.validate_metric_count('2', 3, lang));
            testCase.verifyTrue(ConfigValidator.validate_metric_count('3', 3, lang));

            % Invalid: 4 with max_metrics = 3
            [isValid, err, ~] = ConfigValidator.validate_metric_count('4', 3, lang);
            testCase.verifyFalse(isValid);
            testCase.verifyNotEmpty(err);

            % Validation for max_metrics = 2
            [isValid, ~, val] = ConfigValidator.validate_metric_count('2', 2, lang);
            testCase.verifyTrue(isValid);
            testCase.verifyEqual(val, 2);

            [isValid, err, ~] = ConfigValidator.validate_metric_count('3', 2, lang);
            testCase.verifyFalse(isValid);
            testCase.verifyNotEmpty(err);
        end

        function validate_ranking_mode(testCase, lang)
            % Case: Interactive Ranking Mode Selection Validator
            % Description: Verifies defaults, whitespace trimming, and valid/invalid options for 2- and 3-metric menus.
            import HERA.start.ConfigValidator

            % Mode 2 logic (default = M1_M2, plus M1_M3A, M1_M3B, and M1_POOLED)
            [isValid, ~, val] = ConfigValidator.validate_ranking_mode_2_metrics('', lang);
            testCase.verifyTrue(isValid);
            testCase.verifyEqual(val, 'M1_M2');

            [isValid, ~, val] = ConfigValidator.validate_ranking_mode_2_metrics('1', lang);
            testCase.verifyTrue(isValid);
            testCase.verifyEqual(val, 'M1_M2');

            [isValid, ~, val] = ConfigValidator.validate_ranking_mode_2_metrics('2', lang);
            testCase.verifyTrue(isValid);
            testCase.verifyEqual(val, 'M1_M3A');

            [isValid, ~, val] = ConfigValidator.validate_ranking_mode_2_metrics(' 3 ', lang);
            testCase.verifyTrue(isValid);
            testCase.verifyEqual(val, 'M1_M3B');

            [isValid, ~, val] = ConfigValidator.validate_ranking_mode_2_metrics('4', lang);
            testCase.verifyTrue(isValid);
            testCase.verifyEqual(val, 'M1_POOLED');

            % Invalid 2-metric option
            [isValid, err, ~] = ConfigValidator.validate_ranking_mode_2_metrics('5', lang);
            testCase.verifyFalse(isValid);
            testCase.verifyNotEmpty(err);

            % Mode 3 logic (default = M1_M2_M3, plus M1_M3B_M3B and M1_POOLED)
            [isValid, ~, val] = ConfigValidator.validate_ranking_mode_3_metrics('', lang);
            testCase.verifyTrue(isValid);
            testCase.verifyEqual(val, 'M1_M2_M3');

            [isValid, ~, val] = ConfigValidator.validate_ranking_mode_3_metrics('1', lang);
            testCase.verifyTrue(isValid);
            testCase.verifyEqual(val, 'M1_M2_M3');

            [isValid, ~, val] = ConfigValidator.validate_ranking_mode_3_metrics(" 2 ", lang);
            testCase.verifyTrue(isValid);
            testCase.verifyEqual(val, 'M1_M3B_M3B');

            [isValid, ~, val] = ConfigValidator.validate_ranking_mode_3_metrics(' 3 ', lang);
            testCase.verifyTrue(isValid);
            testCase.verifyEqual(val, 'M1_POOLED');

            % Invalid 3-metric option
            [isValid, err, ~] = ConfigValidator.validate_ranking_mode_3_metrics('4', lang);
            testCase.verifyFalse(isValid);
            testCase.verifyNotEmpty(err);
        end

        function validate_exit_mechanism(testCase, lang)
            % Case: Interactive CLI Exit Command Handler
            % Description: Verifies HERA:UserExit interception for quit tokens while allowing regular input.
            import HERA.start.UserInterface

            % Should throw error for exit commands
            testCase.verifyError(@() UserInterface.check_exit_command('q', lang), 'HERA:UserExit');
            testCase.verifyError(@() UserInterface.check_exit_command('exit', lang), 'HERA:UserExit');
            testCase.verifyError(@() UserInterface.check_exit_command('QUIT', lang), 'HERA:UserExit');

            % Should NOT throw error for normal input
            try
                UserInterface.check_exit_command('y', lang);
                UserInterface.check_exit_command('123', lang);
                UserInterface.check_exit_command('', lang);
            catch
                testCase.verifyFail('Check exit command threw error for valid input.');
            end
        end

        function test_config_validator_edge_cases(testCase, lang)
            % Case: ConfigValidator Boundary and Safe Parsing Checks
            % Description: Verifies that Inf values, non-literal expressions, and duplicate
            %              permutation indices are rejected while valid order vectors pass.

            import HERA.start.ConfigValidator

            [ok_inf, ~, ~] = ConfigValidator.validate_numeric('Inf', 10, true, lang);
            testCase.verifyFalse(ok_inf, 'Inf must be rejected by validate_numeric');

            [ok_eval, ~, ~] = ConfigValidator.validate_metric_order('1+1 2', 2, 3, lang);
            testCase.verifyFalse(ok_eval, 'Non-literal expressions must be rejected');

            [ok_dup, ~, ~] = ConfigValidator.validate_permutation_choice('1 1', 5, lang);
            testCase.verifyFalse(ok_dup, 'Duplicate permutation indices must be rejected');

            [ok_valid, ~, val] = ConfigValidator.validate_metric_order('2 1 3', 3, 3, lang);
            testCase.verifyTrue(ok_valid);
            testCase.verifyEqual(val, [2, 1, 3]);
        end

        function test_action_save_and_io_validators(testCase, lang)
            % Case: Action, Save, Fallback, File-Type & Folder-Content Validators
            % Description: Verifies final action, save choice, yes/no and numeric empty
            %              defaults/negative rejection, file type parsing, and folder
            %              content validation (cancelled, empty, and matching file).

            import HERA.start.ConfigValidator

            % 1. validate_final_action (default, start/new/abort, invalid)
            [ok, ~, val] = ConfigValidator.validate_final_action('', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, lang.general.start_char);
            [ok, ~, val] = ConfigValidator.validate_final_action(upper(lang.general.abort_char), lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, lang.general.abort_char);
            [ok, err, ~] = ConfigValidator.validate_final_action('invalid', lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);

            % 2. validate_save_choice (default=no, yes, invalid)
            [ok, ~, val] = ConfigValidator.validate_save_choice('', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, lang.general.no_char);
            [ok, ~, val] = ConfigValidator.validate_save_choice(lang.general.yes_char, lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, lang.general.yes_char);
            [ok, err, ~] = ConfigValidator.validate_save_choice('z', lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);

            % 3. validate_yes_no default empty fallback
            [ok, ~, val] = ConfigValidator.validate_yes_no('', false, lang);
            testCase.verifyTrue(ok); testCase.verifyFalse(val);

            % 4. validate_numeric default empty fallback & negative rejection
            [ok, ~, val] = ConfigValidator.validate_numeric('', 42, true, lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 42);
            [ok, err, ~] = ConfigValidator.validate_numeric('-1', 5, false, lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);

            % 5. validate_file_type (default .csv, csv, xlsx, invalid)
            [ok, ~, val] = ConfigValidator.validate_file_type('', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, '.csv');
            [ok, ~, val] = ConfigValidator.validate_file_type(lang.general.csv_char, lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, '.csv');
            [ok, ~, val] = ConfigValidator.validate_file_type(lang.general.excel_char, lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, '.xlsx');
            [ok, err, ~] = ConfigValidator.validate_file_type('txt', lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);

            % 6. validate_folder_content (cancelled 0, empty dir, dir with matching file)
            [ok, err, ~] = ConfigValidator.validate_folder_content(0, '.csv', lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);

            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tmp_dir = fixture.Folder;
            [ok, err, ~] = ConfigValidator.validate_folder_content(tmp_dir, '.csv', lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);

            writelines("Subject_ID,A,B", fullfile(tmp_dir, 'M1.csv'));
            [ok, ~, files] = ConfigValidator.validate_folder_content(tmp_dir, '.csv', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(numel(files), 1);
        end

        function test_worker_metric_permutation_and_theme_validators(testCase, lang)
            % Case: Worker Count, Metric Defaults, Permutation Choice & Theme Validators
            % Description: Verifies worker count ('auto' vs positive int), empty defaults
            %              for metric count and 2-metric ranking mode, permutation selection
            %              parsing, and all 4 supported plot themes.

            import HERA.start.ConfigValidator

            % 1. validate_worker_count (default, 'auto', positive int, 0/float/invalid)
            [ok, ~, val] = ConfigValidator.validate_worker_count('', 'auto', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 'auto');
            [ok, ~, val] = ConfigValidator.validate_worker_count('AUTO', 2, lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, lang.general.auto);
            [ok, ~, val] = ConfigValidator.validate_worker_count('4', 'auto', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 4);
            [ok, err, ~] = ConfigValidator.validate_worker_count('0', 'auto', lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);
            [ok, err, ~] = ConfigValidator.validate_worker_count('2.5', 'auto', lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);

            % 2. validate_metric_count default & validate_ranking_mode_2_metrics default
            [ok, ~, val] = ConfigValidator.validate_metric_count('', 3, lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 3);
            [ok, ~, val] = ConfigValidator.validate_ranking_mode_2_metrics('', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 'M1_M2');

            % 3. validate_permutation_choice (empty, 'all', valid indices, out-of-range)
            [ok, ~, val] = ConfigValidator.validate_permutation_choice('', 5, lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 'all');
            [ok, ~, val] = ConfigValidator.validate_permutation_choice(upper(lang.general.all), 5, lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 'all');
            [ok, ~, val] = ConfigValidator.validate_permutation_choice('1 3,5', 5, lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, [1, 3, 5]);
            [ok, err, ~] = ConfigValidator.validate_permutation_choice('6', 5, lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);

            % 4. validate_theme_choice (default, all 4 themes, invalid)
            [ok, ~, val] = ConfigValidator.validate_theme_choice('', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 'light');
            [ok, ~, val] = ConfigValidator.validate_theme_choice('dark', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 'dark');
            [ok, ~, val] = ConfigValidator.validate_theme_choice('light', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 'light');
            [ok, ~, val] = ConfigValidator.validate_theme_choice('colourblind_light', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 'colourblind light');
            [ok, ~, val] = ConfigValidator.validate_theme_choice('colourblind dark', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 'colourblind dark');
            [ok, err, ~] = ConfigValidator.validate_theme_choice('neon', lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);
        end

        function test_bootstrap_threshold_and_bend_validators(testCase, lang)
            % Case: Bootstrap Method, Optional Threshold & Convergence B_end Validators
            % Description: Verifies bootstrap method parsing (including allow_fixed gating),
            %              optional threshold bounds/NaN sentinels, and B_end > B_start check.

            import HERA.start.ConfigValidator

            % 1. validate_bootstrap_method (default, manual/robust/simple, allow_fixed)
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

            % 2. validate_optional_threshold (empty, auto, valid, bounded & non-negative errors)
            [ok, ~, val] = ConfigValidator.validate_optional_threshold('', 0, 1, lang);
            testCase.verifyTrue(ok); testCase.verifyTrue(isnan(val));
            [ok, ~, val] = ConfigValidator.validate_optional_threshold('auto', 0, Inf, lang);
            testCase.verifyTrue(ok); testCase.verifyTrue(isnan(val));
            [ok, ~, val] = ConfigValidator.validate_optional_threshold('0.25', 0, 1, lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 0.25);
            [ok, err, ~] = ConfigValidator.validate_optional_threshold('1.5', 0, 1, lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);
            [ok, err, ~] = ConfigValidator.validate_optional_threshold('-0.1', 0, Inf, lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);

            % 3. validate_convergence_b_end
            [ok, ~, val] = ConfigValidator.validate_convergence_b_end(500, 100, lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 500);
            [ok, err, ~] = ConfigValidator.validate_convergence_b_end(100, 100, lang);
            testCase.verifyFalse(ok); testCase.verifyNotEmpty(err);
        end

    end
end
