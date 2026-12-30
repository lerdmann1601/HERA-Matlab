classdef StartUtils
    % STARTUTILS - Unit Test Cases for HERA.start.Utils Configuration Helpers
    %
    % Description:
    %   Provides modular unit tests for default configuration merging and input
    %   sanitization in +HERA/+start/Utils.m.
    %   Invoked by the master orchestrator +HERA/+test/UnitTests.m.
    %
    % Scope:
    %   - Default Configuration Merging (flat, recursive, dynamic fields, Simple-mode sentinels)
    %   - Input Sanitization & Type Conversion (numeric strings, text_fields, nested cells, strict booleans)
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_fill_defaults_merge_and_sentinels(testCase)
            % Case: Flat/Recursive Default Merging & Empty Sentinel Preservation
            % Description: Verifies missing fields merge recursively while dynamic path
            %              fields and Simple-mode empty sentinels remain intentionally empty.

            import HERA.start.Utils

            %% 1. Flat & Recursive Merging
            defaults = struct('a', 1, 'b', 2, 'sub', struct('x', 100, 'y', 200));
            inputStruct = struct('a', 10, 'sub', struct('x', 999));
            result = Utils.fill_defaults(inputStruct, defaults);

            testCase.verifyEqual(result.a, 10, 'Existing value should be preserved');
            testCase.verifyEqual(result.b, 2, 'Missing value should be filled from defaults');
            testCase.verifyEqual(result.sub.x, 999);
            testCase.verifyEqual(result.sub.y, 200);

            %% 2. Dynamic Path Fields Remain Empty
            dyn_defaults = struct('folderPath', 'C:/Default/Path', 'output_dir', 'C:/Default/Out', 'normal_field', 'default_val');
            dyn_input = struct('folderPath', '', 'output_dir', '', 'normal_field', '');
            dyn_res = Utils.fill_defaults(dyn_input, dyn_defaults);

            testCase.verifyEmpty(dyn_res.folderPath, 'Dynamic path field should remain empty');
            testCase.verifyEmpty(dyn_res.output_dir, 'Dynamic output field should remain empty');
            testCase.verifyEqual(dyn_res.normal_field, 'default_val', 'Standard field should be filled');

            %% 3. Simple-Mode Empty Sentinels Stay Empty Against HERA.default()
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

            %% 4. Non-scalar struct arrays safely reset to scalar defaults
            arr_merged = Utils.fill_defaults([struct('a', 1), struct('a', 2)], defaults);
            testCase.verifyTrue(isscalar(arr_merged));
            testCase.verifyEqual(arr_merged.a, 1);
            testCase.verifyEqual(arr_merged.b, 2);
        end

        function test_clean_struct_and_strict_boolean_parsing(testCase, lang)
            % Case: Numeric String Conversion, Protected Text Fields, Recursive Cells & Strict Booleans
            % Description: Verifies numeric strings convert to double, text_fields (incl. subject_ids)
            %              never coerce, nested cells/structs recurse, and parse_logical_flag avoids
            %              MATLAB's logical('false') == true pitfall.

            import HERA.start.Utils

            inputStruct = struct( ...
                'val1', '3', ...
                'val2', '4.5', ...
                'val3', 'not_a_number', ...
                'folderPath', '2026', ...
                'metric_names', {{'1', '2'}}, ...
                'dataset_names', {{'01', '02'}}, ...
                'subject_ids', {{'001', '002'}}, ...
                'list', {{struct('id', '10'), struct('id', '20')}});

            result = Utils.clean_struct(inputStruct);

            testCase.verifyEqual(result.val1, 3);
            testCase.verifyClass(result.val1, 'double');
            testCase.verifyEqual(result.val2, 4.5);
            testCase.verifyEqual(result.val3, 'not_a_number', 'Non-numeric strings should be untouched');
            testCase.verifyEqual(result.folderPath, '2026', 'Numeric-looking paths must stay text');
            testCase.verifyEqual(result.metric_names, {'1', '2'}, 'Numeric-looking metric names must stay text');
            testCase.verifyEqual(result.dataset_names, {'01', '02'}, 'Numeric-looking dataset names must stay text');
            testCase.verifyEqual(result.subject_ids, {'001', '002'}, 'Numeric-looking subject_ids must stay text');
            testCase.verifyEqual(result.list{1}.id, 10);
            testCase.verifyEqual(result.list{2}.id, 20);
            testCase.verifyClass(result.list{1}.id, 'double');

            % Struct arrays and additional protected text fields ('name', 'Dist')
            arr_res = Utils.clean_struct([struct('name', '007', 'Dist', '123', 'v', '42'), ...
                                          struct('name', '008', 'Dist', '456', 'v', '99')]);
            testCase.verifyEqual(arr_res(1).name, '007');
            testCase.verifyEqual(arr_res(1).Dist, '123');
            testCase.verifyEqual(arr_res(1).v, 42);
            testCase.verifyEqual(arr_res(2).name, '008');
            testCase.verifyEqual(arr_res(2).v, 99);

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

            % Robust convergence resolution matches check_convergence (positive finite scalars, rounded >= 1)
            [r_zero, ~, ~] = Utils.resolve_robust_convergence(struct('smoothing_window', 0, 'convergence_streak_needed', 3));
            [r_st0, ~, ~] = Utils.resolve_robust_convergence(struct('smoothing_window', 3, 'convergence_streak_needed', 0));
            [r_nan, ~, ~] = Utils.resolve_robust_convergence(struct('smoothing_window', NaN, 'convergence_streak_needed', 2));
            [r_frac, sw_f, st_f] = Utils.resolve_robust_convergence(struct('smoothing_window', 2.6, 'convergence_streak_needed', 1.6));
            testCase.verifyFalse(r_zero || r_st0 || r_nan);
            testCase.verifyTrue(r_frac);
            testCase.verifyEqual([sw_f, st_f], [3, 2]);
        end

    end
end
