classdef UnitTests < matlab.unittest.TestCase
    % UNITTESTS - Component Validation Suite for HERA
    %
    % Description:
    %   This class orchestrates the component-level unit tests for the HERA framework.
    %   It manages shared test resources and delegates each test method to focused
    %   domain modules under +HERA/+test/+unit/, mirroring the delegation architecture
    %   of ScientificSuite (+HERA/+test/+cases/).
    %
    % Architecture:
    %   - Delegates internal logic to: +HERA/+test/+unit/*.m
    %       * StartValidators : +start/ConfigValidator & CLI exit checks
    %       * StartUtils      : +start/Utils (fill_defaults, clean_struct) & bootstrap strings
    %       * RunExecution    : +run/get_batch_config, +run/get_parfor_limit & +run/get_target_memory
    %       * RankingGuards   : borda_ranking & fail-fast ranking_mode validation
    %       * PlotInvariants  : +plot/ sorting, bubble scaling, win-loss ordering, histograms, themes, convergence plots
    %       * DataAndOutput   : load_data, get_language, save_log, print_logic_steps & convergence.config
    %   - Manages shared language resources via TestClassSetup
    %
    % Author: Lukas von Erdmannsdorff

    properties
        lang
    end

    methods (TestClassSetup)
        function setup(testCase)
            import HERA.test.TestHelper
            [testCase.lang, ~] = TestHelper.get_test_resources();
        end
    end

    methods (Test)

        %% --- Start Package: Validators ---
        function validate_main_action(testCase)
            import HERA.test.unit.StartValidators
            StartValidators.validate_main_action(testCase, testCase.lang);
        end

        function validate_yes_no(testCase)
            import HERA.test.unit.StartValidators
            StartValidators.validate_yes_no(testCase, testCase.lang);
        end

        function validate_numeric(testCase)
            import HERA.test.unit.StartValidators
            StartValidators.validate_numeric(testCase, testCase.lang);
        end

        function validate_metric_count(testCase)
            import HERA.test.unit.StartValidators
            StartValidators.validate_metric_count(testCase, testCase.lang);
        end

        function validate_ranking_mode(testCase)
            import HERA.test.unit.StartValidators
            StartValidators.validate_ranking_mode(testCase, testCase.lang);
        end

        function validate_exit_mechanism(testCase)
            import HERA.test.unit.StartValidators
            StartValidators.validate_exit_mechanism(testCase, testCase.lang);
        end

        function test_config_validator_edge_cases(testCase)
            import HERA.test.unit.StartValidators
            StartValidators.test_config_validator_edge_cases(testCase, testCase.lang);
        end

        function test_config_validator_full_suite(testCase)
            import HERA.test.unit.StartValidators
            StartValidators.test_config_validator_full_suite(testCase, testCase.lang);
        end

        %% --- Start Package: Utilities & Logic ---
        function test_fill_defaults_basic(testCase)
            import HERA.test.unit.StartUtils
            StartUtils.test_fill_defaults_basic(testCase);
        end

        function test_fill_defaults_recursive(testCase)
            import HERA.test.unit.StartUtils
            StartUtils.test_fill_defaults_recursive(testCase);
        end

        function test_fill_defaults_dynamic_fields(testCase)
            import HERA.test.unit.StartUtils
            StartUtils.test_fill_defaults_dynamic_fields(testCase);
        end

        function test_fill_defaults_preserves_simple_mode(testCase)
            import HERA.test.unit.StartUtils
            StartUtils.test_fill_defaults_preserves_simple_mode(testCase);
        end

        function test_clean_struct_numeric_conversion(testCase)
            import HERA.test.unit.StartUtils
            StartUtils.test_clean_struct_numeric_conversion(testCase);
        end

        function test_clean_struct_recursive_cell(testCase)
            import HERA.test.unit.StartUtils
            StartUtils.test_clean_struct_recursive_cell(testCase);
        end

        function test_bootstrap_summary_strings(testCase)
            import HERA.test.unit.StartUtils
            StartUtils.test_bootstrap_summary_strings(testCase, testCase.lang);
        end

        %% --- Run Package: Execution Logic ---
        function test_batch_fits_memory(testCase)
            import HERA.test.unit.RunExecution
            RunExecution.test_batch_fits_memory(testCase);
        end

        function test_batch_splitting(testCase)
            import HERA.test.unit.RunExecution
            RunExecution.test_batch_splitting(testCase);
        end

        function test_min_batch_size(testCase)
            import HERA.test.unit.RunExecution
            RunExecution.test_min_batch_size(testCase);
        end

        function test_worker_scaling(testCase)
            import HERA.test.unit.RunExecution
            RunExecution.test_worker_scaling(testCase);
        end

        function test_defaults(testCase)
            import HERA.test.unit.RunExecution
            RunExecution.test_defaults(testCase);
        end

        function test_get_target_memory_execution(testCase)
            import HERA.test.unit.RunExecution
            RunExecution.test_get_target_memory_execution(testCase);
        end

        function test_target_memory_constraints(testCase)
            import HERA.test.unit.RunExecution
            RunExecution.test_target_memory_constraints(testCase);
        end

        function test_batch_chunk_alignment_and_ram_safety(testCase)
            import HERA.test.unit.RunExecution
            RunExecution.test_batch_chunk_alignment_and_ram_safety(testCase);
        end

        function test_worker_aware_batch_splitting_and_parfor_limit(testCase)
            import HERA.test.unit.RunExecution
            RunExecution.test_worker_aware_batch_splitting_and_parfor_limit(testCase);
        end

        function test_resolve_fixed_thresholds_and_validators(testCase)
            import HERA.test.unit.RunExecution
            RunExecution.test_resolve_fixed_thresholds_and_validators(testCase);
        end

        %% --- Core Ranking & Borda Guards ---
        function test_borda_single_dataset(testCase)
            import HERA.test.unit.RankingGuards
            RankingGuards.test_borda_single_dataset(testCase);
        end

        function test_ranking_mode_validation(testCase)
            import HERA.test.unit.RankingGuards
            RankingGuards.test_ranking_mode_validation(testCase, testCase.lang);
        end

        function test_lexicographic_modes_axioms(testCase)
            import HERA.test.unit.RankingGuards
            RankingGuards.test_lexicographic_modes_axioms(testCase, testCase.lang);
        end

        function test_pooled_mode_axioms(testCase)
            import HERA.test.unit.RankingGuards
            RankingGuards.test_pooled_mode_axioms(testCase, testCase.lang);
        end

        %% --- Plot Package: Visual Invariants & Edge Cases ---
        function test_detail_comparison_sorting_and_edge_cases(testCase)
            import HERA.test.unit.PlotInvariants
            PlotInvariants.test_detail_comparison_sorting_and_edge_cases(testCase, testCase.lang);
        end

        function test_final_summary_bubble_scaling(testCase)
            import HERA.test.unit.PlotInvariants
            PlotInvariants.test_final_summary_bubble_scaling(testCase, testCase.lang);
        end

        function test_win_loss_matrix_rank_ordering(testCase)
            import HERA.test.unit.PlotInvariants
            PlotInvariants.test_win_loss_matrix_rank_ordering(testCase, testCase.lang);
        end

        function test_threshold_distributions_invariance_and_edge_cases(testCase)
            import HERA.test.unit.PlotInvariants
            PlotInvariants.test_threshold_distributions_invariance_and_edge_cases(testCase, testCase.lang);
        end

        function test_design_themes_and_palettes(testCase)
            import HERA.test.unit.PlotInvariants
            PlotInvariants.test_design_themes_and_palettes(testCase);
        end

        function test_convergence_plots_bca_and_rank(testCase)
            import HERA.test.unit.PlotInvariants
            PlotInvariants.test_convergence_plots_bca_and_rank(testCase, testCase.lang);
        end

        function test_pooled_barplot_and_sankey_guard(testCase)
            import HERA.test.unit.PlotInvariants
            PlotInvariants.test_pooled_barplot_and_sankey_guard(testCase, testCase.lang);
        end

        %% --- Data Loading, Output Logging & Convergence Config ---
        function test_load_data_excel_and_validation_guards(testCase)
            import HERA.test.unit.DataAndOutput
            DataAndOutput.test_load_data_excel_and_validation_guards(testCase, testCase.lang);
        end

        function test_output_logs_and_logic_steps_all_modes(testCase)
            import HERA.test.unit.DataAndOutput
            DataAndOutput.test_output_logs_and_logic_steps_all_modes(testCase, testCase.lang);
        end

        function test_convergence_config_validation(testCase)
            import HERA.test.unit.DataAndOutput
            DataAndOutput.test_convergence_config_validation(testCase);
        end

        %% --- Multi-Metric Data Preparation (Aggregate-then-Rank) ---
        function test_aggregate_metrics_axioms(testCase)
            import HERA.test.unit.DataPreparation
            DataPreparation.test_aggregate_metrics_axioms(testCase);
        end

        function test_aggregate_metrics_edge_cases_and_guards(testCase)
            import HERA.test.unit.DataPreparation
            DataPreparation.test_aggregate_metrics_edge_cases_and_guards(testCase);
        end

        function test_prepare_data_files_json_and_validators(testCase)
            import HERA.test.unit.DataPreparation
            DataPreparation.test_prepare_data_files_json_and_validators(testCase, testCase.lang);
        end

    end
end
