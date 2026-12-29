classdef PlotThemeAndModeGuards
    % PLOTTHEMEANDMODEGUARDS - Unit Tests for Theme Palettes, Pooled Barplot & Sankey Guard
    %
    % Description:
    %   Provides modular unit tests verifying HERA.design theme/palette regimes,
    %   HERA.plot.pooled_ranking_bar semantic coloring and degenerate safety, and
    %   single-stage Sankey skip guards across M1_POOLED and M1.
    %   Invoked by the master orchestrator +HERA/+test/UnitTests.m.
    %
    % Scope:
    %   - design: All 4 themes, palette regimes (Okabe-Ito, Paul Tol Discrete, Smooth Rainbow), power colormaps
    %   - pooled_ranking_bar: Rank ordering, semantic win/neutral/loss colors, zero line, all-zero fallback
    %   - sankey_diagram: Empty gobjects guard for single-stage modes (M1_POOLED and M1)
    %   - borda_consensus & generate_plots: Empty/tied Borda checks and M1_M3A orchestration branch
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_design_themes_and_palettes(testCase)
            % Case: Theme Palette & Colormap Verification across HERA.design
            % Description: Verifies all 4 themes ('light', 'dark', 'colourblind light',
            %              'colourblind dark'), all 3 Sankey palette regimes (N <= 7 Okabe-Ito,
            %              8 <= N <= 23 Paul Tol Discrete, N > 23 Smooth Rainbow), and both
            %              power-analysis colormap branches (has_power_results true/false).

            themes = {'light', 'dark', 'colourblind light', 'colourblind dark'};
            n_regimes = [0, 1, 5, 12, 26]; % Covers N=0, N=1, N<=7 (Okabe-Ito), 8..23 (Paul Tol Discrete), >23 (Smooth Rainbow)

            for t_idx = 1:numel(themes)
                theme_name = themes{t_idx};
                for n_val = n_regimes
                    for has_pwr = [false, true]
                        st = HERA.design(theme_name, n_val, has_pwr);

                        % Validate foreground/background contrast contract (no hardcoded RGB literals)
                        testCase.verifyNotEqual(st.colors.background, st.colors.text, ...
                            sprintf('%s background and text must differ for readability', theme_name));

                        % Validate Sankey ribbon and edge palettes ([N x 3] within [0, 1])
                        testCase.verifyEqual(size(st.sankey.colors), [n_val, 3], ...
                            sprintf('sankey.colors must have [%d x 3] rows for %s', n_val, theme_name));
                        testCase.verifyEqual(size(st.sankey.edge_colors), [n_val, 3], ...
                            sprintf('sankey.edge_colors must have [%d x 3] rows for %s', n_val, theme_name));
                        if n_val > 0
                            testCase.verifyGreaterThanOrEqual(min(st.sankey.colors, [], 'all'), 0);
                            testCase.verifyLessThanOrEqual(max(st.sankey.colors, [], 'all'), 1);
                            testCase.verifyGreaterThanOrEqual(min(st.sankey.edge_colors, [], 'all'), 0);
                            testCase.verifyLessThanOrEqual(max(st.sankey.edge_colors, [], 'all'), 1);
                        end

                        % Validate Win-Loss matrix intensity scaling for power vs no-power
                        if has_pwr
                            testCase.verifyEqual(numel(st.win_loss.intensities), 4);
                            testCase.verifyLessThan(st.win_loss.intensities(1), st.win_loss.intensities(end));
                        else
                            testCase.verifyEqual(numel(unique(st.win_loss.intensities)), 1, ...
                                'Without power analysis, win-loss intensities must be uniform');
                        end
                    end
                end
            end
        end

        function test_pooled_barplot_and_sankey_guard(testCase, lang)
            % Case: Pooled Net-Win Barplot Invariants & Single-Stage Sankey Guard
            % Description: Verifies HERA.plot.pooled_ranking_bar across themes (rank ordering,
            %              semantic win/neutral/loss bar colors, zero reference line, PNG export,
            %              recomputation fallback when swap_details lacks pooled fields, and
            %              all-zero degenerate safety) and verifies sankey_diagram returns empty
            %              gobjects for single-stage modes (M1_POOLED and M1).

            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tmp_dir = fixture.Folder;

            ds_names = {'Alpha', 'Beta', 'Gamma', 'Delta'};
            num_ds = numel(ds_names);

            % Construct results with positive (+3), zero (0), and negative (-1, -2) net scores
            % Final order: Beta(+3), Delta(0), Alpha(-1), Gamma(-2)
            results = struct();
            results.final_order = [2, 4, 1, 3];
            results.final_rank = [3; 1; 4; 2];
            results.intermediate_orders = struct( ...
                'after_metric1', [2, 4, 1, 3], ...
                'after_metric2', [2, 4, 1, 3], ...
                'after_metric3', [2, 4, 1, 3]);
            results.swap_details = struct( ...
                'pooled_wins',       [1; 4; 0; 2], ...
                'pooled_losses',     [2; 1; 2; 2], ...
                'pooled_net_scores', [-1; 3; -2; 0]);

            shared_info = struct();
            shared_info.metric_names = {'Acc', 'F1', 'Robustness'};
            shared_info.dataset_names = ds_names;
            shared_info.num_datasets = num_ds;
            shared_info.config = struct('timestamp', 'TestPooled', 'ranking_mode', 'M1_POOLED');

            %% 1. Colourblind Dark Theme (Semantic Bar Colors, Ordering & Zero Line)
            styles_cb = HERA.design('colourblind dark', num_ds, false);
            h_bar = HERA.test.TestHelper.runQuiet(@() HERA.plot.pooled_ranking_bar(results, shared_info, styles_cb, lang, tmp_dir));
            testCase.addTeardown(@() close(h_bar(isgraphics(h_bar))));

            testCase.verifyTrue(isgraphics(h_bar), 'pooled_ranking_bar must return a valid figure handle');
            testCase.verifyNotEmpty(dir(fullfile(tmp_dir, 'Pooled_Ranking_TestPooled.png')), ...
                'pooled_ranking_bar must save a high-resolution PNG artifact');

            ax_bar = findall(h_bar, 'Type', 'axes');
            testCase.verifyEqual(numel(ax_bar), 1);
            testCase.verifyEqual(cellstr(ax_bar.YTickLabel), {'Beta'; 'Delta'; 'Alpha'; 'Gamma'}, ...
                'Y-axis must follow final_order (Rank 1 at top to Rank N at bottom)');

            bar_obj = findall(ax_bar, 'Type', 'Bar');
            testCase.verifyEqual(bar_obj.YData, [3, 0, -1, -2], 'AbsTol', 1e-12);
            testCase.verifyNotEqual(bar_obj.CData(1, :), bar_obj.CData(2, :), 'Win and neutral bars must differ');
            testCase.verifyNotEqual(bar_obj.CData(1, :), bar_obj.CData(3, :), 'Win and loss bars must differ');
            testCase.verifyNotEqual(bar_obj.CData(2, :), bar_obj.CData(3, :), 'Neutral and loss bars must differ');
            testCase.verifyEqual(bar_obj.CData(3, :), bar_obj.CData(4, :), 'Negative net scores must share loss color');
            xl_zero = findall(ax_bar, 'Type', 'ConstantLine');
            testCase.verifyNotEmpty(xl_zero, 'Zero reference line must be drawn');
            testCase.verifyEqual(xl_zero(1).Value, 0, 'AbsTol', 1e-12);

            %% 2. Degenerate All-Zero + Recomputation Fallback
            res_zero = struct();
            res_zero.final_rank = [1; 2; 3; 4];
            res_zero.all_sig_matrices = {false(num_ds), false(num_ds), false(num_ds)};
            styles_light = HERA.design('light', num_ds, false);
            shared_zero = shared_info; shared_zero.config.timestamp = 'TestPooledZero';
            h_zero = HERA.test.TestHelper.runQuiet(@() HERA.plot.pooled_ranking_bar(res_zero, shared_zero, styles_light, lang, tmp_dir));
            testCase.addTeardown(@() close(h_zero(isgraphics(h_zero))));
            testCase.verifyTrue(isgraphics(h_zero), 'All-zero pooled_ranking_bar must render cleanly without axis collapse');
            ax_z = findall(h_zero, 'Type', 'axes');
            testCase.verifyLessThan(ax_z.XLim(1), ax_z.XLim(2), 'All-zero xlim must remain strictly valid');

            %% 3. Single-Stage Sankey Guard (M1_POOLED & M1)
            h_sk_pool = HERA.test.TestHelper.runQuiet(@() HERA.plot.sankey_diagram(results, shared_info, styles_light, lang, tmp_dir));
            testCase.verifyEmpty(h_sk_pool, 'Sankey diagram must be skipped for single-stage M1_POOLED');

            shared_m1_2m = shared_info;
            shared_m1_2m.metric_names = {'Acc', 'F1'};
            shared_m1_2m.config.ranking_mode = 'M1';
            h_sk_m1 = HERA.test.TestHelper.runQuiet(@() HERA.plot.sankey_diagram(results, shared_m1_2m, styles_light, lang, tmp_dir));
            testCase.verifyEmpty(h_sk_m1, 'Sankey diagram must be skipped for single-stage M1 even with >1 loaded metrics');

            %% 4. Multi-Stage Sankey Stage-Count Contract (2-stage M1_M3B & 3-stage M1_M3B_M3B)
            shared_2s = shared_info;
            shared_2s.metric_names = {'M1', 'M2'};
            shared_2s.config.ranking_mode = 'M1_M3B';
            h_sk_2s = HERA.test.TestHelper.runQuiet(@() HERA.plot.sankey_diagram(results, shared_2s, styles_light, lang, tmp_dir));
            testCase.addTeardown(@() close(h_sk_2s(isgraphics(h_sk_2s))));
            ax_2s = findall(h_sk_2s, 'Type', 'axes');
            testCase.verifyEqual(ax_2s(1).XTick, [1, 2], 'M1_M3B Sankey must render 2 stages');

            shared_3s = shared_info;
            shared_3s.config.ranking_mode = 'M1_M3B_M3B';
            h_sk_3s = HERA.test.TestHelper.runQuiet(@() HERA.plot.sankey_diagram(results, shared_3s, styles_light, lang, tmp_dir));
            testCase.addTeardown(@() close(h_sk_3s(isgraphics(h_sk_3s))));
            ax_3s = findall(h_sk_3s, 'Type', 'axes');
            testCase.verifyEqual(ax_3s(1).XTick, [1, 2, 3], 'M1_M3B_M3B Sankey must render 3 stages');
        end

        function test_generate_plots_m1_m3a_and_borda_contracts(testCase, lang)
            % Case: Smoke/Contract Checks for borda_consensus & generate_plots (M1_M3A branch)
            % Description: Verifies empty/tied Borda consensus plots and exercises the
            %              2-metric M1_M3A orchestration path inside HERA.generate_plots
            %              without running a full bootstrap pipeline.

            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tmp_dir = fixture.Folder;
            gfx_dir = fullfile(tmp_dir, 'Graphics');
            pdf_dir = fullfile(tmp_dir, 'PDF');
            mkdir(gfx_dir);
            mkdir(pdf_dir);

            ds_names = {'A', 'B', 'C'};
            pairs = nchoosek(1:3, 2);
            num_ds = 3;
            num_pairs = size(pairs, 1);
            styles = HERA.design('light', num_ds, false);

            results = struct();
            results.final_order = [2, 1, 3];
            results.final_rank = [2; 1; 3];
            results.intermediate_orders = struct( ...
                'after_metric1', [1, 2, 3], ...
                'after_metric2', [1, 2, 3], ...
                'after_metric3', [2, 1, 3]);
            results.all_sig_matrices = {false(num_ds), [false false false; true false false; false false false]};
            results.all_p_value_matrices = {ones(num_ds) * 0.4, ones(num_ds) * 0.01};
            results.all_alpha_matrices = {ones(num_ds) * 0.05, ones(num_ds) * 0.05};
            results.d_vals_all = [0.05, -0.8; 0.02, -0.1; 0.03, 0.2];
            results.rel_vals_all = [0.01, 0.5; 0.01, 0.1; 0.01, 0.15];
            results.ci_d_all = permute(cat(3, results.d_vals_all - 0.1, results.d_vals_all + 0.1), [1, 3, 2]);
            results.ci_r_all = permute(cat(3, max(0, results.rel_vals_all - 0.05), results.rel_vals_all + 0.05), [1, 3, 2]);
            results.final_bootstrap_ranks = [2, 1, 2, 2; 1, 2, 1, 1; 3, 3, 3, 3];
            results.ci_lower_rank = [1; 1; 3];
            results.ci_upper_rank = [2; 2; 3];
            results.all_permutation_ranks = [2, 1; 1, 2; 3, 3];
            results.borda_results = [];

            shared_info = struct();
            shared_info.output_dir = tmp_dir;
            shared_info.graphics_dir = gfx_dir;
            shared_info.pdf_dir = pdf_dir;
            shared_info.dataset_names = ds_names;
            shared_info.metric_names = {'M1', 'M2'};
            shared_info.num_datasets = num_ds;
            shared_info.pair_idx_all = pairs;
            shared_info.mean_metrics = [10, 5; 10, 15; 9, 8];
            shared_info.std_metrics = ones(num_ds, 2);
            shared_info.plot_theme = 'light';
            shared_info.lang = lang;
            shared_info.config = struct('timestamp', 'TestM1M3A', 'ranking_mode', 'M1_M3A', 'ci_level', 0.95);
            shared_info.h_fig_thr_global = gobjects(0);
            shared_info.h_fig_thr_detailed = gobjects(0);
            shared_info.h_fig_bca_global = gobjects(0);
            shared_info.h_fig_bca_detailed = gobjects(0);
            shared_info.h_fig_rank_conv = gobjects(0);
            shared_info.h_fig_hist_thr = gobjects(0);
            shared_info.h_fig_hist_raw = gobjects(0);
            shared_info.h_fig_hist_z0 = gobjects(0);
            shared_info.h_fig_hist_a = gobjects(0);
            shared_info.h_fig_hist_widths = gobjects(0);
            shared_info.h_fig_hist_rank = gobjects(0);

            %% 1. borda_consensus Empty Guard
            h_empty = HERA.test.TestHelper.runQuiet(@() ...
                HERA.plot.borda_consensus(results, shared_info, styles, lang, tmp_dir));
            testCase.verifyEmpty(h_empty, 'Empty borda_results must return gobjects(0)');

            %% 2. generate_plots M1_M3A with Tied Borda Consensus Results
            results.borda_results = HERA.borda_ranking(results.all_permutation_ranks, ds_names);
            testCase.verifyEqual(num_pairs, 3);
            thresholds = struct('d_thresh', [0.2, 0.2], 'rel_thresh', [0.05, 0.05]);
            HERA.test.TestHelper.runQuiet(@() HERA.generate_plots(results, thresholds, shared_info, styles));

            testCase.verifyNotEmpty(dir(fullfile(gfx_dir, 'Detail_Comparison', 'Correction_Metric3_*.png')));
            testCase.verifyEqual(numel(dir(fullfile(gfx_dir, 'Detail_Comparison', 'Detailplot_*.png'))), 2);
            testCase.verifyNotEmpty(dir(fullfile(gfx_dir, 'Ranking', 'Borda_Plot_*.png')));
            testCase.verifyNotEmpty(dir(fullfile(pdf_dir, 'Ranking_Report_*.pdf')));
            testCase.verifyNotEmpty(dir(fullfile(tmp_dir, 'Final_Report_*.pdf')));

            % Case-insensitive dark theme and explicit axes Color/GridColor propagation
            styles_dark = HERA.design('Dark', num_ds, false);
            testCase.verifyEqual(styles_dark.colors.background, [0, 0, 0]);
            shared_dark = shared_info;
            shared_dark.config.timestamp = 'TestDarkAxes';
            h_rk_dark = HERA.test.TestHelper.runQuiet(@() HERA.plot.ranking_bar(1, [1, 2, 3], ...
                'RankDark', 'Rank', 'Dark %s', 'RankDark.png', shared_dark, styles_dark, lang, gfx_dir));
            testCase.addTeardown(@() close(h_rk_dark(isgraphics(h_rk_dark))));
            ax_rk_dark = findall(h_rk_dark, 'Type', 'axes');
            testCase.verifyEqual(ax_rk_dark.Color, styles_dark.colors.background);
            testCase.verifyEqual(ax_rk_dark.GridColor, styles_dark.colors.grid_color);
            h_det_dark = HERA.test.TestHelper.runQuiet(@() HERA.plot.detail_comparison(1, results, thresholds, ...
                shared_dark, styles_dark, lang, gfx_dir));
            testCase.addTeardown(@() close(h_det_dark(isgraphics(h_det_dark))));
            ax_det_dark = findall(h_det_dark, 'Type', 'axes');
            testCase.verifyTrue(all(arrayfun(@(a) isequal(a.Color, styles_dark.colors.background) && ...
                isequal(a.GridColor, styles_dark.colors.grid_color), ax_det_dark)));
        end

    end
end
