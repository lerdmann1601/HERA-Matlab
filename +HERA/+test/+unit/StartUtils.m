classdef StartUtils
    % STARTUTILS - Unit Test Cases for HERA.start Utilities & Summary Formatting
    %
    % Description:
    %   Provides modular unit tests for default configuration merging and input
    %   sanitization in +HERA/+start/Utils.m as well as bootstrap summary string
    %   formatting in +HERA/+start/UserInterface.m.
    %   Invoked by the master orchestrator +HERA/+test/UnitTests.m.
    %
    % Scope:
    %   - Default Configuration Merging (flat, recursive, dynamic fields, Simple-mode sentinels)
    %   - Input Sanitization & Type Conversion (numeric strings, nested cells/structs)
    %   - Bootstrap Summary Formatting (UserInterface.get_bootstrap_string)
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_fill_defaults_basic(testCase)
            % Case: Basic flat structure merging
            % Description: Verifies that missing fields are filled with defaults.

            import HERA.start.Utils

            defaults.a = 1;
            defaults.b = 2;

            % Input missing 'b'
            inputStruct.a = 10;

            result = Utils.fill_defaults(inputStruct, defaults);

            testCase.verifyEqual(result.a, 10, 'Existing value should be preserved');
            testCase.verifyEqual(result.b, 2, 'Missing value should be filled from defaults');
        end

        function test_fill_defaults_recursive(testCase)
            % Case: Nested structure merging
            % Description: Verifies traversal into sub-structs.

            import HERA.start.Utils

            defaults.sub.x = 100;
            defaults.sub.y = 200;

            % Input has sub struct but is missing 'y'
            inputStruct.sub.x = 999;

            result = Utils.fill_defaults(inputStruct, defaults);

            testCase.verifyEqual(result.sub.x, 999);
            testCase.verifyEqual(result.sub.y, 200);
        end

        function test_fill_defaults_dynamic_fields(testCase)
            % Case: Dynamic fields (Paths, special configs)
            % Description: 'folderPath', 'output_dir' etc. should NOT be auto-filled if empty,
            % as they require explicit user interaction usually.

            import HERA.start.Utils

            defaults.folderPath = 'C:/Default/Path';
            defaults.output_dir = 'C:/Default/Out';
            defaults.normal_field = 'default_val';

            % Input has empty fields
            inputStruct.folderPath = '';
            inputStruct.output_dir = '';
            inputStruct.normal_field = '';

            result = Utils.fill_defaults(inputStruct, defaults);

            testCase.verifyEmpty(result.folderPath, 'Dynamic path field should remain empty');
            testCase.verifyEmpty(result.output_dir, 'Dynamic output field should remain empty');
            testCase.verifyEqual(result.normal_field, 'default_val', 'Standard field should be filled');
        end

        function test_fill_defaults_preserves_simple_mode(testCase)
            % Case: Simple Mode Sentinel Preservation
            % Description: Verifies that explicitly empty smoothing_window and
            %              convergence_streak_needed fields stay empty when filling defaults.

            import HERA.start.Utils

            defs = HERA.default();
            inp = struct();
            inp.bootstrap_thresholds = struct('smoothing_window', [], 'convergence_streak_needed', []);
            inp.bootstrap_ci = struct('smoothing_window', [], 'convergence_streak_needed', []);
            inp.bootstrap_ranks = struct('smoothing_window', [], 'convergence_streak_needed', []);

            merged = Utils.fill_defaults(inp, defs);

            testCase.verifyEmpty(merged.bootstrap_thresholds.smoothing_window);
            testCase.verifyEmpty(merged.bootstrap_thresholds.convergence_streak_needed);
            testCase.verifyEmpty(merged.bootstrap_ci.smoothing_window);
            testCase.verifyEmpty(merged.bootstrap_ranks.smoothing_window);
        end

        function test_clean_struct_numeric_conversion(testCase, lang)
            % Case: Numeric strings to Double conversion & strict boolean parsing
            % Description: "3" should become 3, text_fields (including subject_ids) must stay text,
            %              and Utils.parse_logical_flag must avoid MATLAB logical('false') == true.

            import HERA.start.Utils

            inputStruct.val1 = '3';
            inputStruct.val2 = '4.5';
            inputStruct.val3 = 'not_a_number';
            inputStruct.folderPath = '2026';
            inputStruct.metric_names = {'1', '2'};
            inputStruct.dataset_names = {'01', '02'};
            inputStruct.subject_ids = {'001', '002'};

            result = Utils.clean_struct(inputStruct);

            testCase.verifyEqual(result.val1, 3);
            testCase.verifyClass(result.val1, 'double');

            testCase.verifyEqual(result.val2, 4.5);

            testCase.verifyEqual(result.val3, 'not_a_number', 'Non-numeric strings should be untouched');
            testCase.verifyEqual(result.folderPath, '2026', 'Numeric-looking paths must stay text');
            testCase.verifyEqual(result.metric_names, {'1', '2'}, 'Numeric-looking metric names must stay text');
            testCase.verifyEqual(result.dataset_names, {'01', '02'}, 'Numeric-looking dataset names must stay text');
            testCase.verifyEqual(result.subject_ids, {'001', '002'}, 'Numeric-looking subject_ids must stay text');

            testCase.verifyTrue(Utils.parse_logical_flag(true, 'flag', lang));
            testCase.verifyFalse(Utils.parse_logical_flag(false, 'flag', lang));
            testCase.verifyTrue(Utils.parse_logical_flag(1, 'flag', lang));
            testCase.verifyFalse(Utils.parse_logical_flag(0, 'flag', lang));
            testCase.verifyTrue(Utils.parse_logical_flag('true', 'flag', lang));
            testCase.verifyFalse(Utils.parse_logical_flag('false', 'flag', lang));
            testCase.verifyTrue(Utils.parse_logical_flag('YES', 'flag', lang));
            testCase.verifyFalse(Utils.parse_logical_flag('no', 'flag', lang));
            testCase.verifyError(@() Utils.parse_logical_flag('maybe', 'flag', lang), ...
                'HERA:PrepareData:InvalidBooleanFlag');
        end

        function test_clean_struct_recursive_cell(testCase)
            % Case: Nested Cells and Structs
            % Description: Should deep clean complex data structures.

            import HERA.start.Utils

            % Nested: Struct -> Cell -> Struct
            inputStruct.list = {struct('id', '10'), struct('id', '20')};

            result = Utils.clean_struct(inputStruct);

            testCase.verifyEqual(result.list{1}.id, 10);
            testCase.verifyEqual(result.list{2}.id, 20);
            testCase.verifyClass(result.list{1}.id, 'double');
        end

        function test_bootstrap_summary_strings(testCase, lang)
            % Case: Bootstrap Configuration Formatting
            % Description: Verifies that the summary string accurately reflects Manual,
            %              Robust (Auto), and Simple (Auto) threshold bootstrap settings.

            import HERA.start.UserInterface

            % 1. Manual Configuration
            configManual.manual_B_thr = 500;
            str = UserInterface.get_bootstrap_string(configManual, lang);
            testCase.verifySubstring(str, sprintf(lang.summary.percentile_manual, 500));

            % 2. Robust (Auto) Configuration
            configRobust.bootstrap_thresholds.smoothing_window = 5; % implies robust
            str = UserInterface.get_bootstrap_string(configRobust, lang);
            testCase.verifySubstring(str, lang.summary.percentile_robust);
            testCase.verifyFalse(contains(str, 'Simple'), 'Robust summary must not report Simple mode');

            % 3. Simple (Auto) Configuration
            configSimple.bootstrap_thresholds.smoothing_window = []; % implies simple
            configSimple.bootstrap_thresholds.convergence_tolerance = 0.01;
            str = UserInterface.get_bootstrap_string(configSimple, lang);
            testCase.verifySubstring(str, lang.summary.percentile_simple);
            testCase.verifyFalse(contains(str, 'Robust'), 'Simple summary must not report Robust mode');
        end

    end
end
