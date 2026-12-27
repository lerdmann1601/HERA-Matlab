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
                is_dark = contains(theme_name, 'dark');
                for n_val = n_regimes
                    for has_pwr = [false, true]
                        st = HERA.design(theme_name, n_val, has_pwr);

                        % Validate core background/text contrast
                        if is_dark
                            testCase.verifyEqual(st.colors.background, [0 0 0], ...
                                sprintf('%s must use dark background', theme_name));
                            testCase.verifyEqual(st.colors.text, [1 1 1], ...
                                sprintf('%s must use white text', theme_name));
                        else
                            testCase.verifyEqual(st.colors.background, [1 1 1], ...
                                sprintf('%s must use light background', theme_name));
                            testCase.verifyEqual(st.colors.text, [0 0 0], ...
                                sprintf('%s must use black text', theme_name));
                        end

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
                            testCase.verifyEqual(st.win_loss.intensities, [1, 1, 1, 1]);
                            testCase.verifyEqual(st.win_loss.gray_values, [0, 0, 0, 0]);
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
            testCase.verifyEqual(bar_obj.CData(1, :), styles_cb.colors.win, 'AbsTol', 1e-9, 'Positive net score must use win color');
            testCase.verifyEqual(bar_obj.CData(2, :), styles_cb.colors.p_nonsignificant, 'AbsTol', 1e-9, 'Zero net score must use neutral color');
            testCase.verifyEqual(bar_obj.CData(3, :), styles_cb.colors.loss, 'AbsTol', 1e-9, 'Negative net score must use loss color');
            testCase.verifyEqual(bar_obj.CData(4, :), styles_cb.colors.loss, 'AbsTol', 1e-9);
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
        end

    end
end
