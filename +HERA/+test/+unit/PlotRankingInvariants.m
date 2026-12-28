classdef PlotRankingInvariants
    % PLOTRANKINGINVARIANTS - Unit Tests for Ranking & Comparison Plot Invariants
    %
    % Description:
    %   Provides modular unit tests verifying sorting hierarchies, area-proportional
    %   bubble scaling, and rank-ordered matrix synchronization across the ranking
    %   visualization functions in +HERA/+plot/.
    %   Invoked by the master orchestrator +HERA/+test/UnitTests.m.
    %
    % Scope:
    %   - detail_comparison: Effect-size ordering, tie-breaking, display floor, NaN/empty guards
    %   - final_summary: Global area-proportional bubble scaling, row ordering, NaN filtering
    %   - win_loss_matrix: Final-rank axis synchronization, power intensities, fallback guard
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

            %% 1. Build Fixture Data Covering Every Sorting & Edge-Case Path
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
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tmp_dir = fixture.Folder;

            %% 2. Render & Assert Synchronized Axis Order
            handles = HERA.test.TestHelper.runQuiet(@() HERA.plot.detail_comparison(1, results, thresholds, shared_info, styles, lang, tmp_dir));
            testCase.addTeardown(@() close(handles(isgraphics(handles))));

            testCase.verifyEqual(numel(handles), 1, 'Expected a single figure page for 11 pairs');
            testCase.verifyTrue(isgraphics(handles(1)), 'Returned figure handle must be valid');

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

            %% 3. Assert Display Floor, Raw Signed Delta & Empty-Pair Guard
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
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tmp_dir = fixture.Folder;

            h_fig = HERA.test.TestHelper.runQuiet(@() HERA.plot.final_summary(results, shared_info, styles, lang, tmp_dir));
            testCase.addTeardown(@() close(h_fig(isgraphics(h_fig))));

            testCase.verifyTrue(isgraphics(h_fig), 'final_summary must return a valid figure handle');

            % Locate the visible rank axes (Tile 2) and inspect scatter bubbles per row
            ax_all = findall(h_fig, 'Type', 'axes');
            ax_rank = ax_all(strcmp({ax_all.Visible}, 'on'));
            testCase.verifyEqual(numel(ax_rank), 1, 'Expected one visible rank plot axes');
            testCase.verifyEqual(cellstr(ax_rank.YTickLabel), {'D2'; 'D4'; 'D1'; 'D5'; 'D3'}, ...
                'Rank plot rows must be ordered by final_rank (1..N)');

            sc_objs = findall(ax_rank, 'Type', 'Scatter');
            testCase.verifyEqual(numel(sc_objs), num_ds, 'Expected one scatter series per dataset row');

            % Map scatter SizeData by row y-coordinate (y=1 -> 100%, y=2 -> 50/50, y=3 -> 5x20%, y=4 -> NaN-filtered 100%)
            size_by_row = cell(num_ds, 1);
            for k = 1:numel(sc_objs)
                row_y = round(sc_objs(k).YData(1));
                size_by_row{row_y} = sc_objs(k).SizeData;
                testCase.verifyTrue(all(isfinite(sc_objs(k).SizeData) & sc_objs(k).SizeData > 0), ...
                    'All bubble sizes must be finite and strictly positive');
            end

            % Behavioral invariants (decoupled from internal pixel-scaling formula):
            % 100% == NaN-filtered 100%, equal frequencies tie, and 100% > 50% > 20%.
            testCase.verifyEqual(size_by_row{4}, size_by_row{1}, 'AbsTol', 1e-9, ...
                'NaN bootstrap draws must be filtered so remaining finite draws match 100% certainty');
            testCase.verifyEqual(size_by_row{2}(1), size_by_row{2}(2), 'AbsTol', 1e-9, ...
                'Equal-frequency 50/50 bubbles must have equal areas');
            testCase.verifyEqual(max(size_by_row{3}), min(size_by_row{3}), 'AbsTol', 1e-9, ...
                'Equal-frequency 20% bubbles must have equal areas');
            testCase.verifyGreaterThan(size_by_row{1}, size_by_row{2}(1), ...
                '100% frequency bubble must be strictly larger than 50% bubble');
            testCase.verifyGreaterThan(size_by_row{2}(1), max(size_by_row{3}), ...
                '50% frequency bubble must be strictly larger than 20% bubble');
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
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tmp_dir = fixture.Folder;

            h_fig = HERA.test.TestHelper.runQuiet(@() HERA.plot.win_loss_matrix(results, shared_info, styles, lang, tmp_dir));
            testCase.addTeardown(@() close(h_fig(isgraphics(h_fig))));

            ax_all = findall(h_fig, 'Type', 'axes');
            ax_mat = ax_all(strcmp({ax_all.Visible}, 'on'));
            testCase.verifyEqual(numel(ax_mat), 1);

            expected_names = {'D2'; 'D4'; 'D1'; 'D3'};
            testCase.verifyEqual(cellstr(ax_mat.XTickLabel), expected_names, 'X-axis must follow final_rank order');
            testCase.verifyEqual(cellstr(ax_mat.YTickLabel), expected_names, 'Y-axis must follow final_rank order');

            img = findall(ax_mat, 'Type', 'Image');
            cdata = img.CData;
            % Structural semantic invariants (decoupled from exact RGB scaling formulas)
            c_win  = squeeze(cdata(1, 2, :))'; % D2 vs D4 (Win, power=0.90)
            c_loss = squeeze(cdata(2, 1, :))'; % D4 vs D2 (Loss, power=0.90)
            c_neu  = squeeze(cdata(3, 4, :))'; % D1 vs D3 (Neutral, power=0.30)
            c_diag = squeeze(cdata(1, 1, :))'; % Diagonal
            testCase.verifyEqual(size(cdata), [num_ds, num_ds, 3]);
            testCase.verifyTrue(all(cdata(:) >= 0 & cdata(:) <= 1), 'Matrix RGB values must stay in [0, 1]');
            testCase.verifyNotEqual(c_win, c_loss, 'Upper-triangle Win and lower-triangle Loss must be visually distinct');
            testCase.verifyNotEqual(c_win, c_neu, 'Win and Neutral cells must be visually distinct');
            testCase.verifyNotEqual(c_loss, c_neu, 'Loss and Neutral cells must be visually distinct');
            testCase.verifyNotEqual(c_diag, c_win, 'Diagonal must be visually distinct from Win cells');
            c_win_lo = squeeze(cdata(1, 3, :))'; % D2 vs D1 (Win, power=0.60)
            testCase.verifyEqual(c_win_lo / norm(c_win_lo), c_win / norm(c_win), 'AbsTol', 1e-6, ...
                'Win cells (1,2) and (1,3) must share the same win hue direction despite different power intensities');
            testCase.verifyNotEqual(c_win_lo, c_win, ...
                'Win cells with distinct empirical power (0.90 vs 0.60) must render with distinct intensity');

            % Fallback guard: missing final_rank preserves input order without error
            results_no_rank = rmfield(results, 'final_rank');
            h_fig_fb = HERA.test.TestHelper.runQuiet(@() HERA.plot.win_loss_matrix(results_no_rank, shared_info, styles, lang, tmp_dir));
            testCase.addTeardown(@() close(h_fig_fb(isgraphics(h_fig_fb))));
            ax_fb = findall(h_fig_fb, 'Type', 'axes');
            ax_fb = ax_fb(strcmp({ax_fb.Visible}, 'on'));
            testCase.verifyEqual(cellstr(ax_fb.YTickLabel), ds_names(:), ...
                'Missing final_rank must safely fall back to input order');
        end

    end
end
