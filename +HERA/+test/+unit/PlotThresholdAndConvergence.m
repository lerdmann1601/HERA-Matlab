classdef PlotThresholdAndConvergence
    % PLOTTHRESHOLDANDCONVERGENCE - Unit Tests for Threshold & Convergence Plot Functions
    %
    % Description:
    %   Provides modular unit tests verifying sign/column-order invariance, flush
    %   domain-aligned histogram binning, fixed/mixed threshold overlays, smoothed
    %   convergence curves, elbow markers, and PNG artifact exports across
    %   HERA.plot.threshold_distributions, bca_convergence, and rank_convergence.
    %   Invoked by the master orchestrator +HERA/+test/UnitTests.m.
    %
    % Scope:
    %   - threshold_distributions: |Cliff's Delta| sign invariance, flush domain bins, NaN/KDE guards
    %   - threshold_distributions: All-fixed Plot 1 skip, SEM ConstantLines, and mixed placeholders
    %   - bca_convergence: Robust smoothing + elbow markers & simple/dark rendering
    %   - rank_convergence: Non-converged elbow guide line & converged/dark rendering
    %   - threshold_convergence & bca_distributions: Mixed-mode placeholders & degenerate branches
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_threshold_distributions_sign_invariance_and_bins(testCase, lang)
            % Case: Threshold Distributions |Cliff's Delta| Sign-Invariance, Flush Domain Bins & NaN Guards
            % Description: Verifies that HERA.plot.threshold_distributions Plot 2 uses order-invariant
            %              |Cliff's Delta| in [0, 1] (identical under sign reversal of d_vals_all),
            %              constructs flush equal-width domain-aligned bins without KDE smoothing
            %              or impossible-region overhangs (< 0 or > 1), preserves exact boundary
            %              observations (0 and 1), and handles constant/NaN metrics gracefully.

            data = build_threshold_distribution_data();
            metric_names = {'MetricValid', 'MetricConstBoundary', 'MetricAllNaN'};
            styles = HERA.design('light', 4, false);
            cfg = struct('timestamp', 'TestThrDist');

            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tmp_dir = fixture.Folder;

            %% 1. Render Original & Sign-Flipped Distributions
            [h_thr_1, h_raw_1] = HERA.test.TestHelper.runQuiet(@() ...
                HERA.plot.threshold_distributions(data.boot_d, data.boot_r, data.d_mat, data.r_mat, ...
                data.d_thr, data.r_thr, data.r_thr_b, 100, metric_names, styles, lang, tmp_dir, cfg));
            testCase.addTeardown(@() close([h_thr_1(isgraphics(h_thr_1)), h_raw_1(isgraphics(h_raw_1))]));

            % Flipped signs (-d_mat) simulate reversed input column order
            [h_thr_2, h_raw_2] = HERA.test.TestHelper.runQuiet(@() ...
                HERA.plot.threshold_distributions(data.boot_d, data.boot_r, -data.d_mat, data.r_mat, ...
                data.d_thr, data.r_thr, data.r_thr_b, 100, metric_names, styles, lang, tmp_dir, cfg));
            testCase.addTeardown(@() close([h_thr_2(isgraphics(h_thr_2)), h_raw_2(isgraphics(h_raw_2))]));

            testCase.verifyTrue(isgraphics(h_thr_1) && isgraphics(h_raw_1), 'Both figures must render with constant and NaN metrics');

            %% 2. Verify Sign-Invariance & Flush Domain-Aligned Bins on Plot 2
            ax_raw_1 = findall(h_raw_1, 'Type', 'axes');
            ax_raw_2 = findall(h_raw_2, 'Type', 'axes');
            ax_d1 = ax_raw_1(arrayfun(@(a) strcmp(a.Title.String, 'MetricValid - Cliff''s Delta'), ax_raw_1));
            ax_d2 = ax_raw_2(arrayfun(@(a) strcmp(a.Title.String, 'MetricValid - Cliff''s Delta'), ax_raw_2));
            ax_r1 = ax_raw_1(arrayfun(@(a) strcmp(a.Title.String, 'MetricValid - Rel Diff'), ax_raw_1));
            ax_dc = ax_raw_1(arrayfun(@(a) strcmp(a.Title.String, 'MetricConstBoundary - Cliff''s Delta'), ax_raw_1));

            hist_d1 = findall(ax_d1, 'Type', 'Histogram');
            hist_d2 = findall(ax_d2, 'Type', 'Histogram');
            hist_r1 = findall(ax_r1, 'Type', 'Histogram');
            hist_dc = findall(ax_dc, 'Type', 'Histogram');

            testCase.verifyEqual(hist_d1.Values, hist_d2.Values, 'AbsTol', 1e-12, ...
                '|Cliff''s Delta| histogram must be invariant to dataset column order / sign reversal');
            testCase.verifyEqual(hist_d1.BinEdges, hist_d2.BinEdges, 'AbsTol', 1e-12);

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

            %% 3. Verify Plot 1 (Bootstrap Thresholds) Bins & Absence of KDE Overlays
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
        end

        function test_threshold_distributions_fixed_and_mixed_overlays(testCase, lang)
            % Case: Fixed & Mixed Threshold Overlays in threshold_distributions
            % Description: Verifies (1) all-fixed mode skips Plot 1 and overlays exact
            %              fixed/SEM ConstantLines on Plot 2, and (2) mixed mode shows
            %              placeholders for fixed tiles and histograms for dynamic tiles.

            data = build_threshold_distribution_data();
            styles = HERA.design('light', 4, false);
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tmp_dir = fixture.Folder;

            %% 1. All-Fixed Mode with SEM Override on RelDiff
            cfg_fix = struct('timestamp', 'TestThrFixed', 'fixed_d_thresh', [0.35, 0.50], ...
                'fixed_rel_thresh', [0.05, 0.25], 'fixed_rel_sem_cap', true);
            spec_fix = HERA.run.resolve_fixed_thresholds(cfg_fix, 2, lang);
            [h_thr_f, h_raw_f] = HERA.test.TestHelper.runQuiet(@() HERA.plot.threshold_distributions( ...
                {[], []}, {[], []}, data.d_mat(:, 1:2), data.r_mat(:, 1:2), ...
                [0.35, 0.50], [0.18, 0.25], [NaN, NaN], 0, {'M1', 'M2'}, styles, lang, tmp_dir, cfg_fix, spec_fix));
            testCase.addTeardown(@() close([h_thr_f(isgraphics(h_thr_f)), h_raw_f(isgraphics(h_raw_f))]));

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

            %% 2. Mixed Mode (Placeholder on Fixed Tiles, Histogram on Dynamic Tiles)
            cfg_mix = struct('timestamp', 'TestThrMixed', 'fixed_d_thresh', [0.35, NaN], ...
                'fixed_rel_thresh', [NaN, 0.25], 'fixed_rel_sem_cap', false);
            spec_mix = HERA.run.resolve_fixed_thresholds(cfg_mix, 2, lang);
            [h_thr_m, h_raw_m] = HERA.test.TestHelper.runQuiet(@() HERA.plot.threshold_distributions( ...
                {[], data.boot_d{1}}, {data.boot_r{1}, []}, data.d_mat(:, 1:2), data.r_mat(:, 1:2), ...
                [0.35, 0.30], [0.18, 0.25], [0.12, NaN], 100, {'M1', 'M2'}, styles, lang, tmp_dir, cfg_mix, spec_mix));
            testCase.addTeardown(@() close([h_thr_m(isgraphics(h_thr_m)), h_raw_m(isgraphics(h_raw_m))]));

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
        end

        function test_bca_convergence_plots_robust_and_simple(testCase, lang)
            % Case: BCa Convergence Plots (Robust Smoothing + Elbow & Simple/Dark Mode)
            % Description: Exercises HERA.plot.bca_convergence global and detailed tiled
            %              figures, PNG artifact exports, robust smoothing, and elbow markers.

            [B_vec, overall_stab, stab_mat, cfg, styles_light, styles_dark] = build_convergence_plot_data();
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tmp_dir = fixture.Folder;

            %% 1. Robust Smoothing + Local Elbow Markers (2 Metrics -> 4 Detailed Tiles)
            [h_glob, h_det] = HERA.test.TestHelper.runQuiet(@() HERA.plot.bca_convergence( ...
                B_vec, overall_stab, stab_mat, 150, cfg, {'M1', 'M2'}, tmp_dir, styles_light, lang, [3, 2, 3, 4]));
            testCase.addTeardown(@() close([h_glob(isgraphics(h_glob)), h_det(isgraphics(h_det))]));

            testCase.verifyTrue(isgraphics(h_glob), 'bca_convergence must return a valid global figure');
            testCase.verifyTrue(isgraphics(h_det), 'bca_convergence must return a valid detailed figure');
            testCase.verifyEqual(numel(findall(h_det, 'Type', 'axes')), 4, ...
                '2 metrics x 2 effect types must render 4 detailed convergence tiles');
            testCase.verifyNotEmpty(dir(fullfile(tmp_dir, 'CI_Histograms', '*TestConvPlots*.png')), ...
                'bca_convergence must save global and detailed PNG artifacts');

            %% 2. Simple (Unsmoothed) Mode Without Elbows on Dark Theme (incl. <=0 fallback & fractional window)
            cfg_simple = cfg;
            cfg_simple.timestamp = 'TestConvSimple';
            cfg_simple.bootstrap_ci.smoothing_window = 0; % Non-positive must fall back to Simple Mode without movmean crash
            cfg_simple.bootstrap_ci.convergence_streak_needed = 2;
            [h_glob2, h_det2] = HERA.test.TestHelper.runQuiet(@() HERA.plot.bca_convergence( ...
                B_vec, overall_stab, stab_mat(:, 1, :), 250, cfg_simple, {'M1'}, tmp_dir, styles_dark, lang));
            testCase.addTeardown(@() close([h_glob2(isgraphics(h_glob2)), h_det2(isgraphics(h_det2))]));
            testCase.verifyTrue(isgraphics(h_glob2) && isgraphics(h_det2));
            testCase.verifyEmpty(findall(h_glob2, 'Type', 'Legend'), ...
                'smoothing_window <= 0 must fall back to Simple Mode without drawing a smoothed curve/legend');
            testCase.verifyEqual(numel(findall(h_det2, 'Type', 'axes')), 2, ...
                '1 metric x 2 effect types must render 2 detailed convergence tiles');
            testCase.verifyNotEmpty(dir(fullfile(tmp_dir, 'CI_Histograms', '*TestConvSimple*.png')), ...
                'Simple/dark bca_convergence must save PNG artifacts');

            cfg_frac = cfg;
            cfg_frac.timestamp = 'TestConvFrac';
            cfg_frac.bootstrap_ci.smoothing_window = 2.5;
            [h_gf, h_df] = HERA.test.TestHelper.runQuiet(@() HERA.plot.bca_convergence( ...
                B_vec, overall_stab, stab_mat(:, 1, :), 150, cfg_frac, {'M1'}, tmp_dir, styles_light, lang));
            testCase.addTeardown(@() close([h_gf(isgraphics(h_gf)), h_df(isgraphics(h_df))]));
            testCase.verifyTrue(isgraphics(h_gf) && isgraphics(h_df));
        end

        function test_rank_convergence_plots_elbow_and_converged(testCase, lang)
            % Case: Rank Stability Convergence Plots (Elbow Guide & Converged/Dark Mode)
            % Description: Exercises HERA.plot.rank_convergence for non-converged elbow
            %              marker rendering and converged simple dark-theme rendering.

            [B_vec, overall_stab, ~, cfg, styles_light, styles_dark] = build_convergence_plot_data();

            %% 1. Non-Converged Robust Mode with Elbow Marker (selected_B at Right Edge)
            h_rk1 = HERA.test.TestHelper.runQuiet(@() HERA.plot.rank_convergence( ...
                B_vec, overall_stab, 250, false, 3, cfg, styles_light, lang));
            testCase.addTeardown(@() close(h_rk1(isgraphics(h_rk1))));
            testCase.verifyTrue(isgraphics(h_rk1), 'rank_convergence must return a valid figure (elbow path)');
            ax_rk1 = findall(h_rk1, 'Type', 'axes');
            testCase.verifyNotEmpty(findall(ax_rk1, 'Type', 'ConstantLine'), ...
                'Non-converged rank_convergence with elbow_idx must draw vertical elbow guide line');

            %% 2. Converged Simple Mode Without Elbow on Dark Theme
            cfg_simple = cfg;
            cfg_simple.timestamp = 'TestConvSimple';
            cfg_simple.bootstrap_ranks.smoothing_window = [];
            cfg_simple.bootstrap_ranks.convergence_streak_needed = [];
            h_rk2 = HERA.test.TestHelper.runQuiet(@() HERA.plot.rank_convergence( ...
                B_vec, overall_stab, 150, true, [], cfg_simple, styles_dark, lang));
            testCase.addTeardown(@() close(h_rk2(isgraphics(h_rk2))));
            testCase.verifyTrue(isgraphics(h_rk2), 'rank_convergence must return a valid figure (converged path)');
            ax_rk2 = findall(h_rk2, 'Type', 'axes');
            testCase.verifyEmpty(findall(ax_rk2, 'Type', 'ConstantLine'), ...
                'Converged rank_convergence without elbow_idx must not draw an elbow guide line');

            %% 3. All-NaN Stability Vector & Non-Positive Smoothing Fallback (No Crash)
            cfg_zero_rk = cfg;
            cfg_zero_rk.bootstrap_ranks.smoothing_window = 0;
            h_rk3 = HERA.test.TestHelper.runQuiet(@() HERA.plot.rank_convergence( ...
                B_vec, NaN(size(B_vec)), 150, false, 3, cfg_zero_rk, styles_light, lang));
            testCase.addTeardown(@() close(h_rk3(isgraphics(h_rk3))));
            testCase.verifyTrue(isgraphics(h_rk3), 'rank_convergence must handle all-NaN stability and smoothing_window=0 cleanly');
        end

        function test_threshold_convergence_and_bca_distributions_contracts(testCase, lang)
            % Case: Smoke/Contract Checks for threshold_convergence & bca_distributions
            % Description: Verifies mixed-mode NaN placeholder tiles, local elbow guides,
            %              constant/all-NaN BCa histogram branches, and PNG artifact creation.

            [B_vec, overall_stab, stab_mat, cfg_base, styles_light, ~] = build_convergence_plot_data();
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tmp_dir = fixture.Folder;

            %% 1. threshold_convergence (Mixed NaN Curve, Dynamic All-Inf Curve & Non-Converged Elbow Path)
            stab_mixed = stab_mat;
            stab_mixed(1, 2, :) = NaN; % Fixed threshold metric -> placeholder notice tile
            stab_mixed(2, 2, :) = Inf; % Dynamic unstable metric (med=0, IQR>0) -> must NOT render fixed placeholder
            stability_data = struct( ...
                'global_stability', overall_stab, ...
                'detailed_stability', stab_mixed, ...
                'elbow_indices', [3, NaN, 2, 4], ...
                'converged', false);
            cfg_thr = cfg_base;
            cfg_thr.metric_names = {'M1', 'M2'};
            cfg_thr.bootstrap_thresholds = struct('n_trials', 5, 'smoothing_window', 3, 'convergence_streak_needed', 2);

            [h_tg, h_td] = HERA.test.TestHelper.runQuiet(@() ...
                HERA.plot.threshold_convergence(B_vec, stability_data, 200, cfg_thr, styles_light, lang, tmp_dir));
            testCase.addTeardown(@() close([h_tg(isgraphics(h_tg)), h_td(isgraphics(h_td))]));
            testCase.verifyTrue(isgraphics(h_tg) && isgraphics(h_td));
            ax_td = findall(h_td, 'Type', 'axes');
            testCase.verifyEqual(numel(ax_td), 4);
            fixed_notices = findall(h_td, 'Type', 'Text', 'String', lang.plots.misc.fixed_no_bootstrap);
            testCase.verifyEqual(numel(fixed_notices), 1, ...
                'Only all-NaN fixed threshold tiles (not dynamic all-Inf curves) may render the fixed-threshold placeholder');
            thr_pngs = dir(fullfile(tmp_dir, 'Threshold_Analysis', '*.png'));
            testCase.verifyGreaterThanOrEqual(numel(thr_pngs), 2);
            testCase.verifyTrue(all([thr_pngs.bytes] > 0));

            %% 2. bca_distributions (Standard, Constant, Spread 1e-7, Width > 2 & All-NaN Branches)
            z0_d = [[ -0.2; 0.0; 0.15; 0.3; 0.5 ], [0; 1e-7; 0; 1e-7; 0], NaN(5, 1)];
            a_d  = [[ -0.1; 0.05; 0.1; 0.2; 0.25 ], zeros(5, 1), NaN(5, 1)];
            z0_r = z0_d;
            a_r  = a_d;
            ci_d = cat(2, zeros(5, 1, 3), repmat(reshape([0.2, 0.0, NaN], 1, 1, 3), 5, 1, 1));
            ci_r = ci_d;
            ci_d(:, 2, 1) = [0.1; 0.25; 0.4; 0.55; 2.5];

            [h_z0, h_a, h_w] = HERA.test.TestHelper.runQuiet(@() HERA.plot.bca_distributions( ...
                z0_d, a_d, z0_r, a_r, ci_d, ci_r, {'Var', 'Const', 'AllNaN'}, ...
                styles_light, lang, tmp_dir, 'TestBcaDist', 100));
            testCase.addTeardown(@() close([h_z0(isgraphics(h_z0)), h_a(isgraphics(h_a)), h_w(isgraphics(h_w))]));
            testCase.verifyTrue(isgraphics(h_z0) && isgraphics(h_a) && isgraphics(h_w));
            ax_w = findall(h_w, 'Type', 'axes');
            ax_w_var = ax_w(arrayfun(@(a) strcmp(a.Title.String, 'Var - Cliff''s Delta'), ax_w));
            testCase.verifyGreaterThanOrEqual(ax_w_var.XLim(2), 2.5, 'CI widths > 2 must not be clipped');
            ax_z0 = findall(h_z0, 'Type', 'axes');
            ax_z0_c = ax_z0(arrayfun(@(a) strcmp(a.Title.String, 'Const - Cliff''s Delta'), ax_z0));
            testCase.verifyEqual(numel(findall(ax_z0_c, 'Type', 'Histogram').Values), 1, ...
                'Near-constant spread <= 1e-6 must route through single-bin branch');
            bca_pngs = dir(fullfile(tmp_dir, 'CI_Histograms', '*TestBcaDist*.png'));
            testCase.verifyEqual(numel(bca_pngs), 3);
            testCase.verifyTrue(all([bca_pngs.bytes] > 0));

            % Verify detail_comparison expands RelDiff xlim above 2.0 and final_summary accepts row-vector final_rank
            res_ext = struct('all_p_value_matrices', {{[1, 0.01; 0.01, 1]}}, ...
                'all_alpha_matrices', {{[0.05, 0.05; 0.05, 0.05]}}, ...
                'all_sig_matrices', {{[false, true; false, false]}}, ...
                'd_vals_all', 0.8, 'rel_vals_all', 2.8, ...
                'ci_d_all', reshape([0.5, 0.95], 1, 2, 1), 'ci_r_all', reshape([2.1, 3.2], 1, 2, 1), ...
                'final_rank', [1, 2], 'final_bootstrap_ranks', []);
            sh_ext = struct('metric_names', {{'M1'}}, 'dataset_names', {{'A', 'B'}}, 'num_datasets', 2, ...
                'pair_idx_all', [1, 2], 'mean_metrics', [5; 1], 'std_metrics', [1; 1], ...
                'config', struct('timestamp', 'TestExt', 'ci_level', 0.95));
            h_ext = HERA.test.TestHelper.runQuiet(@() HERA.plot.detail_comparison( ...
                1, res_ext, struct('d_thresh', 0.2, 'rel_thresh', 0.1), sh_ext, styles_light, lang, tmp_dir));
            testCase.addTeardown(@() close(h_ext(isgraphics(h_ext))));
            ax_ext = findall(h_ext, 'Type', 'axes');
            ax_rel = ax_ext(arrayfun(@(a) any(contains(string(a.Title.String), lang.plots.titles.rel_mean_diff)), ax_ext));
            testCase.verifyGreaterThanOrEqual(ax_rel.XLim(2), 3.2, 'RelDiff axis must expand when values exceed 2.0');
            h_sum = HERA.test.TestHelper.runQuiet(@() HERA.plot.final_summary(res_ext, sh_ext, styles_light, lang, tmp_dir));
            testCase.addTeardown(@() close(h_sum(isgraphics(h_sum))));
            testCase.verifyTrue(isgraphics(h_sum), 'final_summary must handle row-vector final_rank and empty bootstrap ranks');
        end

    end
end

function data = build_threshold_distribution_data()
    % BUILD_THRESHOLD_DISTRIBUTION_DATA - Creates synthetic arrays for threshold histogram tests.
    % Builds shared synthetic raw/bootstrap effect-size arrays incl. constant & NaN columns.
    %
    % Outputs:
    %   data - (struct) Contains boot_d, boot_r, d_mat, r_mat, d_thr, r_thr, and r_thr_b.
    d_vals = [-1.0; -0.8; -0.4; 0.0; 0.25; 0.6; 0.8; 1.0; NaN];
    rel_vals = [0.0; 0.12; 0.35; 0.55; 0.90; 1.40; 1.85; 2.0; NaN];
    data = struct();
    data.boot_d = {[0.35; 0.40; 0.45; 0.50; NaN], [1.0; 1.0; 1.0], NaN(5, 1)};
    data.boot_r = {[0.10; 0.15; 0.20; 0.25; NaN], [0.0; 0.0; 0.0], NaN(5, 1)};
    data.d_mat = [d_vals, ones(size(d_vals)), NaN(size(d_vals))];
    data.r_mat = [rel_vals, zeros(size(rel_vals)), NaN(size(rel_vals))];
    data.d_thr = [0.30, 1.0, NaN];
    data.r_thr = [0.18, 0.0, NaN];
    data.r_thr_b = [0.12, 0.0, NaN];
end

function [B_vec, overall_stab, stab_mat, cfg, styles_light, styles_dark] = build_convergence_plot_data()
    % BUILD_CONVERGENCE_PLOT_DATA - Creates synthetic stability curves and theme styles.
    % Builds shared synthetic stability curves, config, and theme styles for convergence plots.
    %
    % Outputs:
    %   B_vec        - (double vector) Bootstrap sample-size grid [50..250].
    %   overall_stab - (double vector) Global stability curve across B_vec.
    %   stab_mat     - (double 3D array) [2 effect types x 2 metrics x 5 steps] curves.
    %   cfg          - (struct) Base config with bootstrap_ci and bootstrap_ranks fields.
    %   styles_light - (struct) Light theme design struct for N=4.
    %   styles_dark  - (struct) Dark theme design struct for N=4.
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
end
