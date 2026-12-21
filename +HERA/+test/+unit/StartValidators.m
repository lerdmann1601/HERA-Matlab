classdef StartValidators
    % STARTVALIDATORS - Unit Test Cases for HERA.start Input Validation & CLI Exit Logic
    %
    % Description:
    %   Provides modular unit tests for +HERA/+start/ConfigValidator.m and
    %   exit-command handling in +HERA/+start/UserInterface.m.
    %   Invoked by the master orchestrator +HERA/+test/UnitTests.m.
    %
    % Scope:
    %   - Main Action Selection (Standard, Manual, Load)
    %   - Yes/No Boolean Parsing
    %   - Numeric Input Validation (Integer, Float, Ranges)
    %   - Metric Count Logic
    %   - Ranking Mode Configuration (M1_M2, M1_M3A)
    %   - CLI Exit Command Interception (HERA:UserExit)
    %   - Boundary & Safe Parsing Checks (Inf, non-literals, duplicate permutations)
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function validate_main_action(testCase, lang)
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
            import HERA.start.ConfigValidator

            % Mode 2 logic
            [isValid, ~, val] = ConfigValidator.validate_ranking_mode_2_metrics('1', lang);
            testCase.verifyTrue(isValid);
            testCase.verifyEqual(val, 'M1_M2');

            [isValid, ~, val] = ConfigValidator.validate_ranking_mode_2_metrics('2', lang);
            testCase.verifyTrue(isValid);
            testCase.verifyEqual(val, 'M1_M3A');

            % Invalid
            [isValid, err, ~] = ConfigValidator.validate_ranking_mode_2_metrics('3', lang);
            testCase.verifyFalse(isValid);
            testCase.verifyNotEmpty(err);
        end

        function validate_exit_mechanism(testCase, lang)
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

    end
end
