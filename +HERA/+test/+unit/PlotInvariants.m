classdef PlotInvariants
    % PLOTINVARIANTS - Unit Test Cases for HERA.plot Visual Invariants & Edge Cases
    %
    % Description:
    %   Provides modular unit tests verifying sorting hierarchies, area-proportional
    %   bubble scaling, rank-ordered matrix synchronization, domain-aligned histogram
    %   binning, sign/column-order invariance, and NaN/empty guards across +HERA/+plot/.
    %   Invoked by the master orchestrator +HERA/+test/UnitTests.m.
    %
    % Scope:
    %   - detail_comparison: Effect-size ordering, tie-breaking, display floor, NaN/empty guards
    %   - final_summary: Global area-proportional bubble scaling, row ordering, NaN filtering
    %   - win_loss_matrix: Final-rank axis synchronization, power intensities, fallback guard
    %   - threshold_distributions: |Cliff's Delta| sign invariance, flush domain bins, NaN guards
    %   - design: All 4 themes, palette regimes (Okabe-Ito, Paul Tol Discrete, Smooth Rainbow), power colormaps
    %   - bca_convergence & rank_convergence: Smoothed robust curves, elbow markers, PNG export
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_detail_comparison_sorting_and_edge_cases(testCase, lang)
            % Case: Detail Comparison Effect-Size-First Sorting and Edge Cases
            % Description: Verifies that HERA.plot.detail_comparison groups significant
            %              (non-neutral) pairs above neutral pairs, orders strictly by
            %              |Cliff's Delta| -> RelDiff -> raw p-value -> pair_idx (decoupled
            %              from the 1e-4 log-axis display floor), handles sign invariance,
            %              1e-16 floating-point ties, untestable/NaN pairs, and empty inputs.

            % Build 5 datasets -> 10 pairs covering every sorting and edge-case path:
            %  1: (D1,D2) sig, |d|=1.0,      rel=0.50, p=1e-5       -> Rank 2 (ceiling tie, higher raw p)
            %  2: (D1,D3) sig, |d|=1.0,      rel=0.50, p=1e-8       -> Rank 1 (ceiling tie, lower raw p < 1e-4)
            %  3: (D1,D4) sig, |d|=0.801,    rel=0.10, p=0.004      -> Rank 3 (real 0.001 delta diff beats reldiff & p)
            %  4: (D1,D5) sig, d=+0.8+2e-16, rel=0.30, p=1e-6       -> Rank 5 (1e-16 tie with pair 5, lower reldiff)
            %  5: (D2,D3) sig, d=-0.80,      rel=0.65, p=0.003      -> Rank 4 (sign-invariant tie with pair 4, higher reldiff)
            %  6: (D2,D4) sig, |d|=0.40,     rel=0.90, p=1e-9       -> Rank 6 (smallest sig |d|, beats all neutral pairs)
            %  7: (D2,D5) neu, |d|=0.95,     rel=0.90, p=0.08       -> Rank 7 (highest tested neutral |d|)
            %  8: (D3,D4) neu, |d|=0.30,     rel=0.20, p=0.25       -> Rank 8 (tested neutral, exact tie with pair 9 -> lower pair_idx)
            %  9: (D3,D5) neu, |d|=0.30,     rel=0.20, p=0.25       -> Rank 9 (tested neutral, exact tie with pair 8 -> higher pair_idx)
            % 10: (D4,D5) neu, |d|=1.0,      rel=0.60, p=NaN        -> Rank 10 (untestable n=1 artifact placed below tested neutral)
            ds_names = {'D1', 'D2', 'D3', 'D4', 'D5', 'D6'};
            pairs = [nchoosek(1:5, 2); 5, 6];
            num_pairs = size(pairs, 1);

            d_vals   = [ 1.0;  -1.0;  0.801;  0.8 + 2e-16; -0.8;  0.4;  0.95;  0.30;  0.30;  1.0;  NaN];
            rel_vals = [0.50;  0.50;  0.10;   0.30;         0.65; 0.90; 0.90;  0.20;  0.20;  0.60;  NaN];
            p_vals   = [1e-5;  1e-8;  0.004;  1e-6;         0.003; 1e-9; 0.08;  0.25;  0.25;  NaN;  NaN];
            is_sig   = [true;  true;  true;   true;         true;  true; false; false; false; false; false];

            n_ds = numel(ds_names);
            p_mat = NaN(n_ds);
            alpha_mat = NaN(n_ds);
            sig_mat = false(n_ds);
            for k = 1:num_pairs
                i = pairs(k, 1);
                j = pairs(k, 2);
                p_mat(i, j) = p_vals(k);
                p_mat(j, i) = p_vals(k);
                if ~isnan(p_vals(k))
                    alpha_mat(i, j) = 0.05 / num_pairs;
                    alpha_mat(j, i) = 0.05 / num_pairs;
                end
                if is_sig(k)
                    if d_vals(k) >= 0
                        sig_mat(i, j) = true;
                    else
                        sig_mat(j, i) = true;
                    end
                end
            end

            results = struct();
            results.all_p_value_matrices = {p_mat};
            results.all_alpha_matrices = {alpha_mat};
            results.all_sig_matrices = {sig_mat};
            results.d_vals_all = d_vals;
            results.rel_vals_all = rel_vals;
            results.ci_d_all = cat(2, d_vals - 0.05, d_vals + 0.05);
            results.ci_r_all = cat(2, max(0, rel_vals - 0.05), rel_vals + 0.05);

            thresholds = struct('d_thresh', 0.2, 'rel_thresh', 0.05);
            shared_info = struct();
            shared_info.metric_names = {'MetricA'};
            shared_info.dataset_names = ds_names;
            shared_info.pair_idx_all = pairs;
            shared_info.config = struct('ci_level', 0.95, 'timestamp', 'TestSort');

            styles = HERA.design('light', n_ds, false);

            tmp_dir = tempname;
            mkdir(tmp_dir);
            cleanup_dir = onCleanup(@() rmdir(tmp_dir, 's'));

            handles = HERA.test.TestHelper.runQuiet(@() HERA.plot.detail_comparison(1, results, thresholds, shared_info, styles, lang, tmp_dir));
            cleanup_fig = onCleanup(@() close(handles(isgraphics(handles))));

            testCase.verifyEqual(numel(handles), 1, 'Expected a single figure page for 11 pairs');
            testCase.verifyTrue(isgraphics(handles(1)), 'Returned figure handle must be valid');

            % Inspect plotted Y-axis labels across all three subplots to verify synchronized order
            ax_all = findall(handles(1), 'Type', 'axes');
            testCase.verifyEqual(numel(ax_all), 3, 'Expected 3 subplots (p-value, Delta, RelDiff)');

            expected_labels = { ...
                'D1 vs D3'; ... % #1: sig, |d|=1.0, rel=0.50, p=1e-8
                'D1 vs D2'; ... % #2: sig, |d|=1.0, rel=0.50, p=1e-5
                'D1 vs D4'; ... % #3: sig, |d|=0.801, rel=0.10, p=0.004
                'D2 vs D3'; ... % #4: sig, |d|=0.80 (-0.80), rel=0.65, p=0.003
                'D1 vs D5'; ... % #5: sig, |d|=0.80 (+0.80+2e-16), rel=0.30, p=1e-6
                'D2 vs D4'; ... % #6: sig, |d|=0.40, rel=0.90, p=1e-9
                'D2 vs D5'; ... % #7: neu, |d|=0.95, rel=0.90, p=0.08
                'D3 vs D4'; ... % #8: neu, |d|=0.30, rel=0.20, p=0.25 (pair_idx 8)
                'D3 vs D5'; ... % #9: neu, |d|=0.30, rel=0.20, p=0.25 (pair_idx 9)
                'D4 vs D5'; ... % #10: neu, untestable p=NaN, |d|=1.0
                'D5 vs D6'  ... % #11: neu, all-NaN disjoint pair
            };
            for a_idx = 1:numel(ax_all)
                testCase.verifyEqual(cellstr(ax_all(a_idx).YTickLabel), expected_labels, ...
                    'Detail comparison plot order must follow sig -> completeness -> |d| -> reldiff -> raw p -> pair_idx');
            end

            % Verify visual p-value floor (1e-4) and NaN preservation on the log p-value subplot
            ax_p = findobj(ax_all, 'XScale', 'log');
            testCase.verifyEqual(numel(ax_p), 1, 'Expected exactly one log-scale p-value subplot');
            bar_p = findobj(ax_p, 'Type', 'Bar');
            testCase.verifyEqual(bar_p.YData(1), 1e-4, 'AbsTol', 1e-8, 'p <= 1e-4 bars must stay clamped to 1e-4 display floor');
            testCase.verifyTrue(isnan(bar_p.YData(10)) && isnan(bar_p.YData(11)), ...
                'Missing p-values must remain NaN on the log p-value subplot');

            % Verify raw signed Cliff's Delta values remain intact (only sort key is rounded/abs)
            ax_d = ax_all(arrayfun(@(a) isequal(a.XLim, [-1.1, 1.1]), ax_all));
            testCase.verifyEqual(numel(ax_d), 1, 'Expected Cliff''s Delta subplot with [-1.1, 1.1] XLim');
            bar_d = findobj(ax_d, 'Type', 'Bar');
            testCase.verifyEqual(bar_d.YData(1), -1.0, 'AbsTol', 1e-12, 'Signed Cliff''s Delta must be preserved on #1');
            testCase.verifyEqual(bar_d.YData(4), -0.8, 'AbsTol', 1e-12, 'Signed Cliff''s Delta must be preserved on #4');
            testCase.verifyEqual(bar_d.YData(5), 0.8 + 2e-16, 'AbsTol', 1e-15, 'Raw Cliff''s Delta must not be mutated by sort tolerance');
            testCase.verifyTrue(isnan(bar_d.YData(11)), 'All-NaN pair must remain NaN on Cliff''s Delta subplot');

            % Verify empty-pair guard returns empty gobjects without throwing
            shared_empty = shared_info;
            shared_empty.pair_idx_all = zeros(0, 2);
            empty_handles = HERA.plot.detail_comparison(1, results, thresholds, shared_empty, styles, lang, tmp_dir);
            testCase.verifyEmpty(empty_handles, 'Empty pair_idx_all should return empty graphics array');

            clear cleanup_fig cleanup_dir;
        end

        function test_final_summary_bubble_scaling(testCase, lang)
            % Case: Final Summary Global Area-Proportional Bubble Scaling
            % Description: Verifies that bootstrap rank frequency bubbles in HERA.plot.final_summary
            %              are globally normalized by valid bootstrap draws per dataset (matching
            %              borda_consensus.m) so 100% certainty renders strictly larger than 50%
            %              and 5x20% uncertainty, stays within adaptive bounds, and tolerates NaNs.

            ds_names = {'D1', 'D2', 'D3', 'D4', 'D5'};
            num_ds = numel(ds_names);
            B = 100;

            % Scrambled input order so sorting by final_rank is also verified:
            % D2=Rank 1 (100% at 1), D4=Rank 2 (50/50 at 2,3), D1=Rank 3 (5x20% uniform),
            % D5=Rank 4 (NaN-contaminated, 100% of finite draws at 4), D3=Rank 5 (100% at 5).
            boot_ranks = zeros(num_ds, B);
            boot_ranks(2, :) = 1;
            boot_ranks(4, :) = [repmat(2, 1, 50), repmat(3, 1, 50)];
            boot_ranks(1, :) = repmat(1:5, 1, 20);
            boot_ranks(5, :) = [repmat(4, 1, 80), NaN(1, 20)];
            boot_ranks(3, :) = 5;

            results = struct();
            results.final_rank = [3; 1; 5; 2; 4];
            results.final_bootstrap_ranks = boot_ranks;
            results.ci_lower_rank = [1; 1; 5; 2; 4];
            results.ci_upper_rank = [5; 1; 5; 3; 4];

            shared_info = struct();
            shared_info.metric_names = {'M1', 'M2'};
            shared_info.dataset_names = ds_names;
            shared_info.num_datasets = num_ds;
            shared_info.mean_metrics = [(1:5)', (5:-1:1)'];
            shared_info.std_metrics = ones(num_ds, 2) * 0.1;
            shared_info.config = struct('ci_level', 0.95, 'timestamp', 'TestBubbles');

            styles = HERA.design('light', num_ds, false);
            tmp_dir = tempname;
            mkdir(tmp_dir);
            cleanup_dir = onCleanup(@() rmdir(tmp_dir, 's'));

            h_fig = HERA.test.TestHelper.runQuiet(@() HERA.plot.final_summary(results, shared_info, styles, lang, tmp_dir));
            cleanup_fig = onCleanup(@() close(h_fig(isgraphics(h_fig))));

            testCase.verifyTrue(isgraphics(h_fig), 'final_summary must return a valid figure handle');

            % Locate the visible rank axes (Tile 2) and inspect scatter bubbles per row
            ax_all = findall(h_fig, 'Type', 'axes');
            ax_rank = ax_all(strcmp({ax_all.Visible}, 'on'));
            testCase.verifyEqual(numel(ax_rank), 1, 'Expected one visible rank plot axes');
            testCase.verifyEqual(cellstr(ax_rank.YTickLabel), {'D2'; 'D4'; 'D1'; 'D5'; 'D3'}, ...
                'Rank plot rows must be ordered by final_rank (1..N)');
            testCase.verifyFalse(contains(ax_rank.XLabel.String, 'log-frequency'), ...
                'X-axis label must reflect linear frequency scaling rather than log-frequency');

            sc_objs = findall(ax_rank, 'Type', 'Scatter');
            testCase.verifyEqual(numel(sc_objs), num_ds, 'Expected one scatter series per dataset row');

            % Map scatter SizeData by row y-coordinate (y=1 -> 100%, y=2 -> 50/50, y=3 -> 5x20%, y=4 -> NaN-filtered 100%)
            max_expected = min(360, max(180, round(2400 / max(num_ds, 6))));
            min_expected = max(25, round(max_expected * 0.12));
            size_by_row = cell(num_ds, 1);
            for k = 1:numel(sc_objs)
                row_y = round(sc_objs(k).YData(1));
                size_by_row{row_y} = sc_objs(k).SizeData;
            end

            testCase.verifyEqual(size_by_row{1}, max_expected, 'AbsTol', 1e-9, ...
                '100% bootstrap certainty must map exactly to max_bubble_size');
            testCase.verifyEqual(size_by_row{2}, repmat(min_expected + 0.5 * (max_expected - min_expected), 1, 2), ...
                'AbsTol', 1e-9, '50/50 split must map linearly to 50% bubble area');
            testCase.verifyEqual(size_by_row{3}, repmat(min_expected + 0.2 * (max_expected - min_expected), 1, 5), ...
                'AbsTol', 1e-9, 'Uniform 5x20% split must scale to 20% area, strictly smaller than 100%');
            testCase.verifyEqual(size_by_row{4}, max_expected, 'AbsTol', 1e-9, ...
                'NaN bootstrap draws must be filtered so remaining finite draws normalize cleanly to 1.0');
            testCase.verifyLessThan(max(size_by_row{3}), size_by_row{1}, ...
                '20% frequency bubbles must be strictly smaller than 100% bubbles across rows');

            clear cleanup_fig cleanup_dir;
        end

        function test_win_loss_matrix_rank_ordering(testCase, lang)
            % Case: Win-Loss Matrix Final-Rank Ordering & Synchronization
            % Description: Verifies that HERA.plot.win_loss_matrix orders rows and columns by
            %              final_rank (invariant to input column order), synchronizes directional
            %              wins/losses and power intensities with the reordered axes, and falls
            %              back cleanly when final_rank is absent.

            ds_names = {'D1', 'D2', 'D3', 'D4'};
            num_ds = numel(ds_names);
            pairs = nchoosek(1:num_ds, 2);

            % Final rank order: Rank 1 = D2 (idx 2), Rank 2 = D4 (idx 4), Rank 3 = D1 (idx 1), Rank 4 = D3 (idx 3)
            sig_mat = false(num_ds);
            sig_mat(2, 4) = true; % Rank 1 (D2) beats Rank 2 (D4) -> must appear at (row 1, col 2)
            sig_mat(2, 1) = true; % Rank 1 (D2) beats Rank 3 (D1) -> must appear at (row 1, col 3)
            sig_mat(4, 3) = true; % Rank 2 (D4) beats Rank 4 (D3) -> must appear at (row 2, col 4)

            % Assign distinct power per pair (pair (2,4) is pair #5 -> power 0.90 -> level 4)
            power_vec = [0.10; 0.30; 0.60; 0.15; 0.90; 0.40];

            results = struct();
            results.final_rank = [3; 1; 4; 2];
            results.all_sig_matrices = {sig_mat};
            results.power_results = struct('power_matrices', {{power_vec}});

            shared_info = struct();
            shared_info.metric_names = {'Metric1'};
            shared_info.dataset_names = ds_names;
            shared_info.num_datasets = num_ds;
            shared_info.pair_idx_all = pairs;
            shared_info.config = struct('timestamp', 'TestWinLoss');

            styles = HERA.design('colourblind light', num_ds, true);
            tmp_dir = tempname;
            mkdir(tmp_dir);
            cleanup_dir = onCleanup(@() rmdir(tmp_dir, 's'));

            h_fig = HERA.test.TestHelper.runQuiet(@() HERA.plot.win_loss_matrix(results, shared_info, styles, lang, tmp_dir));
            cleanup_fig = onCleanup(@() close(h_fig(isgraphics(h_fig))));

            ax_all = findall(h_fig, 'Type', 'axes');
            ax_mat = ax_all(strcmp({ax_all.Visible}, 'on'));
            testCase.verifyEqual(numel(ax_mat), 1);

            expected_names = {'D2'; 'D4'; 'D1'; 'D3'};
            testCase.verifyEqual(cellstr(ax_mat.XTickLabel), expected_names, 'X-axis must follow final_rank order');
            testCase.verifyEqual(cellstr(ax_mat.YTickLabel), expected_names, 'Y-axis must follow final_rank order');

            img = findall(ax_mat, 'Type', 'Image');
            cdata = img.CData;
            % Cell (1,2) is D2 vs D4 (Win, power=0.90 -> intensity level 4)
            testCase.verifyEqual(squeeze(cdata(1, 2, :))', styles.colors.win * styles.win_loss.intensities(4), ...
                'AbsTol', 1e-9, 'Upper-triangle (Rank 1 vs Rank 2) cell must encode Win with level-4 power');
            % Cell (2,1) is D4 vs D2 (Loss, power=0.90 -> intensity level 4)
            testCase.verifyEqual(squeeze(cdata(2, 1, :))', styles.colors.loss * styles.win_loss.intensities(4), ...
                'AbsTol', 1e-9, 'Lower-triangle (Rank 2 vs Rank 1) cell must encode Loss with level-4 power');
            % Cell (3,4) is D1 vs D3 (Neutral, pair (1,3) -> power=0.30 -> level 2)
            testCase.verifyEqual(squeeze(cdata(3, 4, :))', ones(1, 3) * styles.win_loss.gray_values(2), ...
                'AbsTol', 1e-9, 'Neutral cell must encode neutral gray at its synchronized power level');
            % Diagonal cell (1,1)
            testCase.verifyEqual(squeeze(cdata(1, 1, :))', styles.win_loss.diag_color, 'AbsTol', 1e-9);

            % Fallback guard: missing final_rank preserves input order without error
            results_no_rank = rmfield(results, 'final_rank');
            h_fig_fb = HERA.test.TestHelper.runQuiet(@() HERA.plot.win_loss_matrix(results_no_rank, shared_info, styles, lang, tmp_dir));
            cleanup_fb = onCleanup(@() close(h_fig_fb(isgraphics(h_fig_fb))));
            ax_fb = findall(h_fig_fb, 'Type', 'axes');
            ax_fb = ax_fb(strcmp({ax_fb.Visible}, 'on'));
            testCase.verifyEqual(cellstr(ax_fb.YTickLabel), ds_names(:), ...
                'Missing final_rank must safely fall back to input order');

            clear cleanup_fb cleanup_fig cleanup_dir;
        end

        function test_threshold_distributions_invariance_and_edge_cases(testCase, lang)
            % Case: Threshold Distributions |Cliff's Delta| Sign-Invariance, Flush Domain Bins, and NaN Guards
            % Description: Verifies that HERA.plot.threshold_distributions Plot 2 uses order-invariant
            %              |Cliff's Delta| in [0, 1] (identical under sign reversal of d_vals_all),
            %              constructs flush equal-width domain-aligned bins without KDE smoothing
            %              or impossible-region overhangs (< 0 or > 1), preserves exact boundary
            %              observations (0 and 1), and handles constant/NaN metrics gracefully.

            d_vals = [-1.0; -0.8; -0.4; 0.0; 0.25; 0.6; 0.8; 1.0; NaN];
            rel_vals = [0.0; 0.12; 0.35; 0.55; 0.90; 1.40; 1.85; 2.0; NaN];
            boot_d = {[0.35; 0.40; 0.45; 0.50; NaN], [1.0; 1.0; 1.0], NaN(5, 1)};
            boot_r = {[0.10; 0.15; 0.20; 0.25; NaN], [0.0; 0.0; 0.0], NaN(5, 1)};

            d_mat = [d_vals, ones(size(d_vals)), NaN(size(d_vals))];
            r_mat = [rel_vals, zeros(size(rel_vals)), NaN(size(rel_vals))];
            d_thr = [0.30, 1.0, NaN];
            r_thr = [0.18, 0.0, NaN];
            r_thr_b = [0.12, 0.0, NaN];

            metric_names = {'MetricValid', 'MetricConstBoundary', 'MetricAllNaN'};
            styles = HERA.design('light', 4, false);
            cfg = struct('timestamp', 'TestThrDist');

            tmp_dir = tempname;
            mkdir(tmp_dir);
            cleanup_dir = onCleanup(@() rmdir(tmp_dir, 's'));

            % Run 1: Original signs
            [h_thr_1, h_raw_1] = HERA.test.TestHelper.runQuiet(@() ...
                HERA.plot.threshold_distributions(boot_d, boot_r, d_mat, r_mat, d_thr, r_thr, r_thr_b, 100, metric_names, styles, lang, tmp_dir, cfg));
            cleanup_1 = onCleanup(@() close([h_thr_1(isgraphics(h_thr_1)), h_raw_1(isgraphics(h_raw_1))]));

            % Run 2: Flipped signs (-d_mat) simulating reversed input column order
            [h_thr_2, h_raw_2] = HERA.test.TestHelper.runQuiet(@() ...
                HERA.plot.threshold_distributions(boot_d, boot_r, -d_mat, r_mat, d_thr, r_thr, r_thr_b, 100, metric_names, styles, lang, tmp_dir, cfg));
            cleanup_2 = onCleanup(@() close([h_thr_2(isgraphics(h_thr_2)), h_raw_2(isgraphics(h_raw_2))]));

            testCase.verifyTrue(isgraphics(h_thr_1) && isgraphics(h_raw_1), 'Both figures must render with constant and NaN metrics');

            % Locate MetricValid and MetricConstBoundary subplots on both raw figures
            ax_raw_1 = findall(h_raw_1, 'Type', 'axes');
            ax_raw_2 = findall(h_raw_2, 'Type', 'axes');
            ax_d1 = ax_raw_1(arrayfun(@(a) strcmp(a.Title.String, 'MetricValid - Cliff''s Delta'), ax_raw_1));
            ax_d2 = ax_raw_2(arrayfun(@(a) strcmp(a.Title.String, 'MetricValid - Cliff''s Delta'), ax_raw_2));
            ax_r1 = ax_raw_1(arrayfun(@(a) strcmp(a.Title.String, 'MetricValid - Rel Diff'), ax_raw_1));
            ax_dc = ax_raw_1(arrayfun(@(a) strcmp(a.Title.String, 'MetricConstBoundary - Cliff''s Delta'), ax_raw_1));

            testCase.verifyEqual(ax_d1.XLabel.String, '|Cliff''s Delta|', ...
                'Raw Cliff''s Delta histogram must label X-axis as |Cliff''s Delta|');

            % Histogram values and bin edges must be bit-identical under sign flip (column-order invariance)
            hist_d1 = findall(ax_d1, 'Type', 'Histogram');
            hist_d2 = findall(ax_d2, 'Type', 'Histogram');
            hist_r1 = findall(ax_r1, 'Type', 'Histogram');
            hist_dc = findall(ax_dc, 'Type', 'Histogram');

            testCase.verifyEqual(hist_d1.Values, hist_d2.Values, 'AbsTol', 1e-12, ...
                '|Cliff''s Delta| histogram must be invariant to dataset column order / sign reversal');
            testCase.verifyEqual(hist_d1.BinEdges, hist_d2.BinEdges, 'AbsTol', 1e-12);

            % Flush domain-aligned equal-width bins: strictly within [0, 1] / [0, 2], all points captured, no KDE
            testCase.verifyEqual(sum(hist_d1.Values), 1.0, 'AbsTol', 1e-12, 'All finite |Cliff''s Delta| values incl. 0 and 1 must be binned');
            testCase.verifyEqual(sum(hist_r1.Values), 1.0, 'AbsTol', 1e-12, 'All finite RelDiff values incl. 0 and 2 must be binned');
            testCase.verifyGreaterThanOrEqual(hist_d1.BinEdges(1), 0, '|Cliff''s Delta| bins must not extend below 0');
            testCase.verifyLessThanOrEqual(hist_d1.BinEdges(end), 1, '|Cliff''s Delta| bins must not extend above 1');
            testCase.verifyGreaterThanOrEqual(hist_r1.BinEdges(1), 0, 'RelDiff bins must not extend below 0');
            testCase.verifyLessThanOrEqual(hist_r1.BinEdges(end), 2, 'RelDiff bins must not extend above 2');
            testCase.verifyEqual(diff(hist_d1.BinEdges), repmat(hist_d1.BinEdges(2) - hist_d1.BinEdges(1), 1, numel(hist_d1.Values)), ...
                'AbsTol', 1e-12, 'All |Cliff''s Delta| bins must have strictly equal width');
            testCase.verifyEqual(ax_d1.XLim, [hist_d1.BinEdges(1), hist_d1.BinEdges(end)], 'AbsTol', 1e-12);
            testCase.verifyEqual(ax_r1.XLim, [hist_r1.BinEdges(1), hist_r1.BinEdges(end)], 'AbsTol', 1e-12);

            % Constant boundary data (all |d| = 1) must remain strictly inside [0, 1]
            testCase.verifyGreaterThanOrEqual(hist_dc.BinEdges(1), 0);
            testCase.verifyLessThanOrEqual(hist_dc.BinEdges(end), 1);
            testCase.verifyEqual(sum(hist_dc.Values), 1.0, 'AbsTol', 1e-12);

            % Plot 1 (Bootstrap Thresholds) must likewise use flush domain-aligned bins without >1 overhang
            ax_thr_1 = findall(h_thr_1, 'Type', 'axes');
            ax_td1 = ax_thr_1(arrayfun(@(a) strcmp(a.Title.String, 'MetricValid - Cliff''s Delta'), ax_thr_1));
            ax_tdc = ax_thr_1(arrayfun(@(a) strcmp(a.Title.String, 'MetricConstBoundary - Cliff''s Delta'), ax_thr_1));
            ax_tr1 = ax_thr_1(arrayfun(@(a) strcmp(a.Title.String, 'MetricValid - Rel Diff'), ax_thr_1));
            hist_td1 = findall(ax_td1, 'Type', 'Histogram');
            hist_tdc = findall(ax_tdc, 'Type', 'Histogram');
            hist_tr1 = findall(ax_tr1, 'Type', 'Histogram');

            testCase.verifyGreaterThanOrEqual(hist_td1.BinEdges(1), 0);
            testCase.verifyLessThanOrEqual(hist_td1.BinEdges(end), 1);
            testCase.verifyEqual(sum(hist_td1.Values), 1.0, 'AbsTol', 1e-12);
            testCase.verifyLessThanOrEqual(hist_tdc.BinEdges(end), 1, 'Plot 1 constant |d|=1 bar must not extend past 1');
            testCase.verifyGreaterThanOrEqual(hist_tr1.BinEdges(1), 0);
            testCase.verifyLessThanOrEqual(hist_tr1.BinEdges(end), 2);
            testCase.verifyEqual(sum(hist_tr1.Values), 1.0, 'AbsTol', 1e-12);

            % Pure probability histogram: no KDE overlay line
            testCase.verifyEmpty(findall(ax_d1, 'Type', 'Line'), 'Raw |Cliff''s Delta| histogram must not draw a KDE overlay');
            testCase.verifyEmpty(findall(ax_r1, 'Type', 'Line'), 'Raw RelDiff histogram must not draw a KDE overlay');

            % --- Fixed & Mixed Threshold Overlay Verification ---
            % 1. All-fixed with SEM override on RelDiff -> Plot 1 skipped; Plot 2 overlays exact ConstantLines
            cfg_fix = struct('timestamp', 'TestThrFixed', 'fixed_d_thresh', [0.35, 0.50], ...
                'fixed_rel_thresh', [0.05, 0.25], 'fixed_rel_sem_cap', true);
            spec_fix = HERA.run.resolve_fixed_thresholds(cfg_fix, 2, lang);
            [h_thr_f, h_raw_f] = HERA.test.TestHelper.runQuiet(@() HERA.plot.threshold_distributions( ...
                {[], []}, {[], []}, d_mat(:, 1:2), r_mat(:, 1:2), ...
                [0.35, 0.50], [0.18, 0.25], [NaN, NaN], 0, {'M1', 'M2'}, styles, lang, tmp_dir, cfg_fix, spec_fix));
            cleanup_f = onCleanup(@() close([h_thr_f(isgraphics(h_thr_f)), h_raw_f(isgraphics(h_raw_f))]));

            testCase.verifyEmpty(h_thr_f, 'Plot 1 must be skipped when all thresholds are fixed');
            testCase.verifyTrue(isgraphics(h_raw_f), 'Plot 2 must still render in all-fixed mode');
            ax_raw_f = findall(h_raw_f, 'Type', 'axes');
            ax_fd1 = ax_raw_f(arrayfun(@(a) strcmp(a.Title.String, 'M1 - Cliff''s Delta'), ax_raw_f));
            ax_fr1 = ax_raw_f(arrayfun(@(a) strcmp(a.Title.String, 'M1 - Rel Diff'), ax_raw_f));
            ax_fr2 = ax_raw_f(arrayfun(@(a) strcmp(a.Title.String, 'M2 - Rel Diff'), ax_raw_f));
            xl_fd1 = findall(ax_fd1, 'Type', 'ConstantLine');
            xl_fr1 = findall(ax_fr1, 'Type', 'ConstantLine');
            xl_fr2 = findall(ax_fr2, 'Type', 'ConstantLine');
            testCase.verifyEqual(sort([xl_fd1.Value]), 0.35, 'AbsTol', 1e-12, 'Fixed Cliff''s Delta line must be drawn at 0.35');
            testCase.verifyEqual(sort([xl_fr1.Value]), [0.05, 0.18], 'AbsTol', 1e-12, 'SEM-capped fixed RelDiff must draw both fixed (0.05) and SEM (0.18) lines');
            testCase.verifyEqual(sort([xl_fr2.Value]), 0.25, 'AbsTol', 1e-12, 'Uncapped fixed RelDiff must draw only the fixed (0.25) line');

            % 2. Mixed mode -> Plot 1 renders placeholder on fixed tiles & histogram on dynamic tiles;
            %    Plot 2 draws ConstantLine ONLY on fixed tiles (and none on dynamic tiles)
            cfg_mix = struct('timestamp', 'TestThrMixed', 'fixed_d_thresh', [0.35, NaN], ...
                'fixed_rel_thresh', [NaN, 0.25], 'fixed_rel_sem_cap', false);
            spec_mix = HERA.run.resolve_fixed_thresholds(cfg_mix, 2, lang);
            [h_thr_m, h_raw_m] = HERA.test.TestHelper.runQuiet(@() HERA.plot.threshold_distributions( ...
                {[], boot_d{1}}, {boot_r{1}, []}, d_mat(:, 1:2), r_mat(:, 1:2), ...
                [0.35, 0.30], [0.18, 0.25], [0.12, NaN], 100, {'M1', 'M2'}, styles, lang, tmp_dir, cfg_mix, spec_mix));
            cleanup_m = onCleanup(@() close([h_thr_m(isgraphics(h_thr_m)), h_raw_m(isgraphics(h_raw_m))]));

            testCase.verifyTrue(isgraphics(h_thr_m) && isgraphics(h_raw_m), 'Both plots must render in mixed mode');
            ax_thr_m = findall(h_thr_m, 'Type', 'axes');
            ax_raw_m = findall(h_raw_m, 'Type', 'axes');
            ax_mt_d1 = ax_thr_m(arrayfun(@(a) strcmp(a.Title.String, 'M1 - Cliff''s Delta'), ax_thr_m));
            ax_mt_d2 = ax_thr_m(arrayfun(@(a) strcmp(a.Title.String, 'M2 - Cliff''s Delta'), ax_thr_m));
            ax_mr_d1 = ax_raw_m(arrayfun(@(a) strcmp(a.Title.String, 'M1 - Cliff''s Delta'), ax_raw_m));
            ax_mr_d2 = ax_raw_m(arrayfun(@(a) strcmp(a.Title.String, 'M2 - Cliff''s Delta'), ax_raw_m));
            testCase.verifyEmpty(findall(ax_mt_d1, 'Type', 'Histogram'), 'Fixed tile in Plot 1 must show placeholder, not histogram');
            testCase.verifyNotEmpty(findall(ax_mt_d2, 'Type', 'Histogram'), 'Dynamic tile in Plot 1 must show bootstrap histogram');
            testCase.verifyEqual([findall(ax_mr_d1, 'Type', 'ConstantLine').Value], 0.35, 'AbsTol', 1e-12);
            testCase.verifyEmpty(findall(ax_mr_d2, 'Type', 'ConstantLine'), 'Dynamic tile in Plot 2 must not draw a fixed threshold line');

            clear cleanup_m cleanup_f cleanup_2 cleanup_1 cleanup_dir;
        end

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

        function test_convergence_plots_bca_and_rank(testCase, lang)
            % Case: BCa & Rank Stability Convergence Plots (Robust Smoothing + Elbow Markers)
            % Description: Exercises HERA.plot.bca_convergence (both global + detailed tiled
            %              figures, PNG exports, robust smoothing, and elbow markers) and
            %              HERA.plot.rank_convergence (converged smoothed + non-converged elbow).

            tmp_dir = tempname;
            mkdir(tmp_dir);
            cleanup_dir = onCleanup(@() rmdir(tmp_dir, 's'));

            B_vec = [50, 100, 150, 200, 250];
            overall_stab = [0.12, 0.08, 0.05, 0.03, 0.025];
            % [2 effect types x 2 metrics x 5 steps]
            stab_mat = zeros(2, 2, numel(B_vec));
            stab_mat(1, 1, :) = [0.14, 0.09, 0.05, 0.03, 0.02];
            stab_mat(1, 2, :) = [0.11, 0.08, 0.05, 0.03, 0.025];
            stab_mat(2, 1, :) = [0.13, 0.07, 0.04, 0.03, 0.028];
            stab_mat(2, 2, :) = [0.10, 0.08, 0.06, 0.035, 0.027];

            cfg = struct();
            cfg.timestamp = 'TestConvPlots';
            cfg.bootstrap_ci = struct('n_trials', 5, 'smoothing_window', 3, 'convergence_streak_needed', 2);
            cfg.bootstrap_ranks = struct('n_trials', 5, 'smoothing_window', 3, 'convergence_streak_needed', 2);

            styles_light = HERA.design('light', 4, false);
            styles_dark = HERA.design('dark', 4, false);

            % 1. BCa convergence with robust smoothing + local elbow markers (2 metrics -> 4 tiles)
            [h_glob, h_det] = HERA.test.TestHelper.runQuiet(@() HERA.plot.bca_convergence( ...
                B_vec, overall_stab, stab_mat, 150, cfg, {'M1', 'M2'}, tmp_dir, styles_light, lang, [3, 2, 3, 4]));
            cleanup_bca1 = onCleanup(@() close([h_glob(isgraphics(h_glob)), h_det(isgraphics(h_det))]));

            testCase.verifyTrue(isgraphics(h_glob), 'bca_convergence must return a valid global figure');
            testCase.verifyTrue(isgraphics(h_det), 'bca_convergence must return a valid detailed figure');
            testCase.verifyEqual(numel(findall(h_det, 'Type', 'axes')), 4, ...
                '2 metrics x 2 effect types must render 4 detailed convergence tiles');
            testCase.verifyNotEmpty(dir(fullfile(tmp_dir, 'CI_Histograms', '*TestConvPlots*.png')), ...
                'bca_convergence must save global and detailed PNG artifacts');

            % 2. BCa convergence in simple (unsmoothed) mode without elbows on dark theme
            cfg_simple = cfg;
            cfg_simple.timestamp = 'TestConvSimple';
            cfg_simple.bootstrap_ci.smoothing_window = [];
            cfg_simple.bootstrap_ci.convergence_streak_needed = [];
            [h_glob2, h_det2] = HERA.test.TestHelper.runQuiet(@() HERA.plot.bca_convergence( ...
                B_vec, overall_stab, stab_mat(:, 1, :), 250, cfg_simple, {'M1'}, tmp_dir, styles_dark, lang));
            cleanup_bca2 = onCleanup(@() close([h_glob2(isgraphics(h_glob2)), h_det2(isgraphics(h_det2))]));
            testCase.verifyTrue(isgraphics(h_glob2) && isgraphics(h_det2));

            % 3. Rank convergence: non-converged with robust smoothing + elbow marker (selected_B at right edge)
            h_rk1 = HERA.test.TestHelper.runQuiet(@() HERA.plot.rank_convergence( ...
                B_vec, overall_stab, 250, false, 3, cfg, styles_light, lang));
            cleanup_rk1 = onCleanup(@() close(h_rk1(isgraphics(h_rk1))));
            testCase.verifyTrue(isgraphics(h_rk1), 'rank_convergence must return a valid figure (elbow path)');
            ax_rk1 = findall(h_rk1, 'Type', 'axes');
            testCase.verifyNotEmpty(findall(ax_rk1, 'Type', 'ConstantLine'), ...
                'Non-converged rank_convergence with elbow_idx must draw vertical elbow guide line');

            % 4. Rank convergence: converged without elbow in simple mode
            cfg_simple.bootstrap_ranks.smoothing_window = [];
            cfg_simple.bootstrap_ranks.convergence_streak_needed = [];
            h_rk2 = HERA.test.TestHelper.runQuiet(@() HERA.plot.rank_convergence( ...
                B_vec, overall_stab, 150, true, [], cfg_simple, styles_dark, lang));
            cleanup_rk2 = onCleanup(@() close(h_rk2(isgraphics(h_rk2))));
            testCase.verifyTrue(isgraphics(h_rk2), 'rank_convergence must return a valid figure (converged path)');

            clear cleanup_rk2 cleanup_rk1 cleanup_bca2 cleanup_bca1 cleanup_dir;
        end

        function test_pooled_barplot_and_sankey_guard(testCase, lang)
            % Case: Pooled Net-Win Barplot Invariants & Single-Stage Sankey Guard
            % Description: Verifies HERA.plot.pooled_ranking_bar across themes (rank ordering,
            %              semantic win/neutral/loss bar colors, zero reference line, PNG export,
            %              recomputation fallback when swap_details lacks pooled fields, and
            %              all-zero degenerate safety) and verifies sankey_diagram returns empty
            %              gobjects for single-stage modes (M1_POOLED and M1).

            tmp_dir = tempname;
            mkdir(tmp_dir);
            cleanup_dir = onCleanup(@() rmdir(tmp_dir, 's'));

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

            % 1. Verify pooled_ranking_bar on colourblind dark theme (semantic bar colors + ordering + zero line)
            styles_cb = HERA.design('colourblind dark', num_ds, false);
            h_bar = HERA.test.TestHelper.runQuiet(@() HERA.plot.pooled_ranking_bar(results, shared_info, styles_cb, lang, tmp_dir));
            clean_bar = onCleanup(@() close(h_bar(isgraphics(h_bar))));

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

            % 2. Degenerate all-zero + recomputation fallback when swap_details lacks pooled fields
            res_zero = struct();
            res_zero.final_rank = [1; 2; 3; 4];
            res_zero.all_sig_matrices = {false(num_ds), false(num_ds), false(num_ds)};
            styles_light = HERA.design('light', num_ds, false);
            shared_zero = shared_info; shared_zero.config.timestamp = 'TestPooledZero';
            h_zero = HERA.test.TestHelper.runQuiet(@() HERA.plot.pooled_ranking_bar(res_zero, shared_zero, styles_light, lang, tmp_dir));
            clean_zero = onCleanup(@() close(h_zero(isgraphics(h_zero))));
            testCase.verifyTrue(isgraphics(h_zero), 'All-zero pooled_ranking_bar must render cleanly without axis collapse');
            ax_z = findall(h_zero, 'Type', 'axes');
            testCase.verifyLessThan(ax_z.XLim(1), ax_z.XLim(2), 'All-zero xlim must remain strictly valid');

            % 3. Single-stage Sankey guard: M1_POOLED (3 metrics) and M1 (2 metrics) must return empty gobjects
            h_sk_pool = HERA.test.TestHelper.runQuiet(@() HERA.plot.sankey_diagram(results, shared_info, styles_light, lang, tmp_dir));
            testCase.verifyEmpty(h_sk_pool, 'Sankey diagram must be skipped for single-stage M1_POOLED');

            shared_m1_2m = shared_info;
            shared_m1_2m.metric_names = {'Acc', 'F1'};
            shared_m1_2m.config.ranking_mode = 'M1';
            h_sk_m1 = HERA.test.TestHelper.runQuiet(@() HERA.plot.sankey_diagram(results, shared_m1_2m, styles_light, lang, tmp_dir));
            testCase.verifyEmpty(h_sk_m1, 'Sankey diagram must be skipped for single-stage M1 even with >1 loaded metrics');

            clear clean_zero clean_bar cleanup_dir;
        end

    end
end
