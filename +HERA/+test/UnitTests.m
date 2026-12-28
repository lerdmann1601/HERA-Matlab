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
    %   - Delegates internal logic to 14 modules under +HERA/+test/+unit/*.m:
    %       * StartValidators             : +start/ConfigValidator & CLI exit checks
    %       * StartUtils                  : +start/Utils (fill_defaults, clean_struct) & bootstrap strings
    %       * RunExecution                : +run/get_batch_config, get_parfor_limit, get_target_memory & fixed thresholds
    %       * RankingGuards               : borda_ranking & fail-fast ranking_mode validation
    %       * LexicographicAxioms         : M1_M3B & M1_M3B_M3B decision-theoretic axioms & edge cases
    %       * PooledAxioms                : M1_POOLED non-hierarchical axioms & edge cases
    %       * PlotRankingInvariants       : detail_comparison, final_summary & win_loss_matrix invariants
    %       * PlotThresholdAndConvergence : threshold_distributions, bca_convergence & rank_convergence
    %       * PlotThemeAndModeGuards      : HERA.design themes, pooled_ranking_bar & Sankey single-stage guard
    %       * DataLoading                 : load_data (.xlsx/CSV/in-memory guards) & get_language
    %       * OutputReporting             : save_log & print_logic_steps across all modes and cycle rollback
    %       * ConvergenceConfig           : +analysis/+convergence/config defaults, overrides & error guards
    %       * AggregateMetrics            : +stats/aggregate_metrics axioms, NaN policies & error guards
    %       * DataPreparationIO           : prepare_data I/O, JSON/batch round-trips, validators & en.json keys
    %   - Manages shared language resources via TestClassSetup
    %   - Organizes methods with TestTags for selective suite execution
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

    methods (TestMethodTeardown)
        function cleanupFigures(~)
            % Ensure no figures from direct plot calls persist between tests.
            close('all', 'force');
        end
    end

    methods (Test, TestTags = {'Unit', 'Start'})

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

        function test_action_save_and_io_validators(testCase)
            import HERA.test.unit.StartValidators
            StartValidators.test_action_save_and_io_validators(testCase, testCase.lang);
        end

        function test_worker_metric_permutation_and_theme_validators(testCase)
            import HERA.test.unit.StartValidators
            StartValidators.test_worker_metric_permutation_and_theme_validators(testCase, testCase.lang);
        end

        function test_bootstrap_threshold_and_bend_validators(testCase)
            import HERA.test.unit.StartValidators
            StartValidators.test_bootstrap_threshold_and_bend_validators(testCase, testCase.lang);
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
            StartUtils.test_clean_struct_numeric_conversion(testCase, testCase.lang);
        end

        function test_clean_struct_recursive_cell(testCase)
            import HERA.test.unit.StartUtils
            StartUtils.test_clean_struct_recursive_cell(testCase);
        end

        function test_bootstrap_summary_strings(testCase)
            import HERA.test.unit.StartUtils
            StartUtils.test_bootstrap_summary_strings(testCase, testCase.lang);
        end

    end

    methods (Test, TestTags = {'Unit', 'Run'})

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

    end

    methods (Test, TestTags = {'Unit', 'Ranking'})

        %% --- Core Ranking, Borda Guards & Mode Axioms ---
        function test_borda_single_dataset(testCase)
            import HERA.test.unit.RankingGuards
            RankingGuards.test_borda_single_dataset(testCase);
        end

        function test_ranking_mode_validation(testCase)
            import HERA.test.unit.RankingGuards
            RankingGuards.test_ranking_mode_validation(testCase, testCase.lang);
        end

        function test_m1_m3b_cluster_resolution_and_m1_barrier(testCase)
            import HERA.test.unit.LexicographicAxioms
            LexicographicAxioms.test_m1_m3b_cluster_resolution_and_m1_barrier(testCase, testCase.lang);
        end

        function test_m1_m3b_m3b_two_level_refinement_and_pareto(testCase)
            import HERA.test.unit.LexicographicAxioms
            LexicographicAxioms.test_m1_m3b_m3b_two_level_refinement_and_pareto(testCase, testCase.lang);
        end

        function test_lexicographic_column_invariance_nan_hotpath_and_cycle(testCase)
            import HERA.test.unit.LexicographicAxioms
            LexicographicAxioms.test_lexicographic_column_invariance_nan_hotpath_and_cycle(testCase, testCase.lang);
        end

        function test_pooled_metric_permutation_and_scale_invariance(testCase)
            import HERA.test.unit.PooledAxioms
            PooledAxioms.test_pooled_metric_permutation_and_scale_invariance(testCase, testCase.lang);
        end

        function test_pooled_loss_sensitivity_noise_immunity_and_tiebreak(testCase)
            import HERA.test.unit.PooledAxioms
            PooledAxioms.test_pooled_loss_sensitivity_noise_immunity_and_tiebreak(testCase, testCase.lang);
        end

        function test_pooled_column_invariance_nan_hotpath_and_cycle(testCase)
            import HERA.test.unit.PooledAxioms
            PooledAxioms.test_pooled_column_invariance_nan_hotpath_and_cycle(testCase, testCase.lang);
        end

    end

    methods (Test, TestTags = {'Unit', 'Plot'})

        %% --- Plot Package: Visual Invariants & Edge Cases ---
        function test_detail_comparison_sorting_and_edge_cases(testCase)
            import HERA.test.unit.PlotRankingInvariants
            PlotRankingInvariants.test_detail_comparison_sorting_and_edge_cases(testCase, testCase.lang);
        end

        function test_final_summary_bubble_scaling(testCase)
            import HERA.test.unit.PlotRankingInvariants
            PlotRankingInvariants.test_final_summary_bubble_scaling(testCase, testCase.lang);
        end

        function test_win_loss_matrix_rank_ordering(testCase)
            import HERA.test.unit.PlotRankingInvariants
            PlotRankingInvariants.test_win_loss_matrix_rank_ordering(testCase, testCase.lang);
        end

        function test_threshold_distributions_sign_invariance_and_bins(testCase)
            import HERA.test.unit.PlotThresholdAndConvergence
            PlotThresholdAndConvergence.test_threshold_distributions_sign_invariance_and_bins(testCase, testCase.lang);
        end

        function test_threshold_distributions_fixed_and_mixed_overlays(testCase)
            import HERA.test.unit.PlotThresholdAndConvergence
            PlotThresholdAndConvergence.test_threshold_distributions_fixed_and_mixed_overlays(testCase, testCase.lang);
        end

        function test_bca_convergence_plots_robust_and_simple(testCase)
            import HERA.test.unit.PlotThresholdAndConvergence
            PlotThresholdAndConvergence.test_bca_convergence_plots_robust_and_simple(testCase, testCase.lang);
        end

        function test_rank_convergence_plots_elbow_and_converged(testCase)
            import HERA.test.unit.PlotThresholdAndConvergence
            PlotThresholdAndConvergence.test_rank_convergence_plots_elbow_and_converged(testCase, testCase.lang);
        end

        function test_design_themes_and_palettes(testCase)
            import HERA.test.unit.PlotThemeAndModeGuards
            PlotThemeAndModeGuards.test_design_themes_and_palettes(testCase);
        end

        function test_pooled_barplot_and_sankey_guard(testCase)
            import HERA.test.unit.PlotThemeAndModeGuards
            PlotThemeAndModeGuards.test_pooled_barplot_and_sankey_guard(testCase, testCase.lang);
        end

    end

    methods (Test, TestTags = {'Unit', 'DataOutput'})

        %% --- Data Loading, Output Logging & Convergence Config ---
        function test_load_data_excel_and_mixed_csv(testCase)
            import HERA.test.unit.DataLoading
            DataLoading.test_load_data_excel_and_mixed_csv(testCase, testCase.lang);
        end

        function test_load_data_file_and_in_memory_guards(testCase)
            import HERA.test.unit.DataLoading
            DataLoading.test_load_data_file_and_in_memory_guards(testCase, testCase.lang);
        end

        function test_output_logs_and_logic_steps_hierarchical_modes(testCase)
            import HERA.test.unit.OutputReporting
            OutputReporting.test_output_logs_and_logic_steps_hierarchical_modes(testCase, testCase.lang);
        end

        function test_output_logs_and_logic_steps_cycle_m1_and_pooled(testCase)
            import HERA.test.unit.OutputReporting
            OutputReporting.test_output_logs_and_logic_steps_cycle_m1_and_pooled(testCase, testCase.lang);
        end

        function test_convergence_config_defaults_and_overrides(testCase)
            import HERA.test.unit.ConvergenceConfig
            ConvergenceConfig.test_convergence_config_defaults_and_overrides(testCase);
        end

        function test_convergence_config_fail_fast_guards(testCase)
            import HERA.test.unit.ConvergenceConfig
            ConvergenceConfig.test_convergence_config_fail_fast_guards(testCase);
        end

    end

    methods (Test, TestTags = {'Unit', 'DataPrep'})

        %% --- Multi-Metric Data Preparation (Aggregate-then-Rank) ---
        function test_aggregate_metrics_axioms(testCase)
            import HERA.test.unit.AggregateMetrics
            AggregateMetrics.test_aggregate_metrics_axioms(testCase);
        end

        function test_aggregate_metrics_edge_cases_and_nan_policies(testCase)
            import HERA.test.unit.AggregateMetrics
            AggregateMetrics.test_aggregate_metrics_edge_cases_and_nan_policies(testCase);
        end

        function test_aggregate_metrics_fail_fast_guards(testCase)
            import HERA.test.unit.AggregateMetrics
            AggregateMetrics.test_aggregate_metrics_fail_fast_guards(testCase);
        end

        function test_prepare_defaults_and_validators(testCase)
            import HERA.test.unit.DataPreparationIO
            DataPreparationIO.test_prepare_defaults_and_validators(testCase, testCase.lang);
        end

        function test_prepare_data_csv_xlsx_memory_and_batch_roundtrip(testCase)
            import HERA.test.unit.DataPreparationIO
            DataPreparationIO.test_prepare_data_csv_xlsx_memory_and_batch_roundtrip(testCase, testCase.lang);
        end

        function test_prepare_data_guards_bool_parsing_and_lang_keys(testCase)
            import HERA.test.unit.DataPreparationIO
            DataPreparationIO.test_prepare_data_guards_bool_parsing_and_lang_keys(testCase, testCase.lang);
        end

    end
end
