classdef AggregateTasksWorkflow
    % AGGREGATETASKSWORKFLOW - End-to-End & Zero-Recompute System Tests for HERA.aggregate_tasks
    %
    % Description:
    %   Validates the complete multi-task workflow across Layer 1 and Layer 2:
    %     - 3-task End-to-End execution (CSVs, data_*.json with weak_rank & bootstrap weak ranks,
    %       MultiTask_<ts>.txt RAII diary integrity, 3 Layer-2 CSVs, multitask_data_*.json,
    %       4 theme-aware PNG plots, top-level summary PNG, and 4-page MultiTask_Report PDF)
    %     - Zero-Recompute reload from Ranking_* folders & data_*.json -> 100% bit-identity
    %     - Legacy data_*.json fallback (missing weak ranks -> consistent 'raw' fallback)
    %     - Batch CLI dispatch via HERA.start_ranking('multitask', json)
    %     - Strategy A (parallel_tasks) == Strategy B (parallel_within_task) == Serial bit-identity
    %     - Automated en.json key integrity verification across all multi-task production files.
    %   Invoked by the master orchestrator +HERA/+test/SystemTests.m.
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_EndToEnd_ZeroRecompute_LegacyAndReports(testCase, tempDir)
            % Case: 3-Task End-to-End Pipeline, Reports, Zero-Recompute Bit-Identity & Legacy Fallback

            fprintf('\n[SystemTest] Multi-Task Aggregation (End-to-End, Zero-Recompute, Legacy & Reports)...\n');

            [lang, ~] = HERA.test.TestHelper.get_test_resources();
            [tasks_e2e, ~] = build_three_task_csv_fixture(tempDir);

            out_e2e = fullfile(tempDir, 'e2e_out');
            cfg_e2e = struct( ...
                'mode', 'additive', ...
                'rank_source', 'auto', ...
                'B_agg', 200, ...
                'ci_level', 0.95, ...
                'missing_models', 'strict', ...
                'collapse_rank_drop', 2, ...
                'reproducible', true, ...
                'seed', 123, ...
                'task_seed_stride', 1000, ...
                'num_workers', 'auto', ...
                'scheduling_mode', 'auto', ...
                'create_reports', true, ...
                'plot_theme', 'colourblind dark', ...
                'quiet_mode', false, ...
                'output_dir', out_e2e, ...
                'task_defaults', struct( ...
                    'manual_B_thr', 15, ...
                    'manual_B_ci', 15, ...
                    'manual_B_rank', 20, ...
                    'create_reports', false, ...
                    'create_csvs', true, ...
                    'quiet_mode', true), ...
                'tasks', {tasks_e2e});

            %% 1. Run 3-Task End-to-End Pipeline (with Full Reports & Diary Hygiene Verification)
            warnState = warning('off', 'all');
            cleanWarn = onCleanup(@() warning(warnState));
            origLog = get(0, 'DiaryFile');
            origState = get(0, 'Diary');
            [e2e_txt, res_e2e, files_e2e] = HERA.test.TestHelper.captureOutputPreserveDiary( ...
                @() HERA.aggregate_tasks(cfg_e2e));
            clear cleanWarn;

            testCase.verifyEqual(lower(get(0, 'Diary')), lower(origState), ...
                'Caller diary state must be preserved after HERA.aggregate_tasks');
            if strcmpi(origState, 'on')
                testCase.verifyEqual(get(0, 'DiaryFile'), origLog, ...
                    'Active caller diary file path must be preserved after HERA.aggregate_tasks');
            end

            % Verify Layer-1 task subfolders contain CSVs + data_*.json with weak ranks
            testCase.verifyTrue(isfolder(files_e2e.output_dir));
            testCase.verifyEqual(res_e2e.meta.rank_source_used, 'weak');
            testCase.verifyEqual(res_e2e.meta.n_tasks, 3);
            testCase.verifyEqual(res_e2e.meta.n_models, 4);

            ranking_dirs = cell(1, 3);
            data_jsons = cell(1, 3);
            task_ids = {'Organ_Liver', 'Organ_Brain', 'Organ_Lung'};
            for t = 1:3
                t_root = fullfile(files_e2e.output_dir, 'Tasks', task_ids{t});
                r_dirs = dir(fullfile(t_root, 'Ranking_*'));
                r_dirs = r_dirs([r_dirs.isdir]);
                testCase.verifyNotEmpty(r_dirs, sprintf('Task %s must create a Ranking_* subfolder', task_ids{t}));
                ranking_dirs{t} = fullfile(t_root, r_dirs(1).name);
                j_files = dir(fullfile(ranking_dirs{t}, 'Output', 'data_*.json'));
                testCase.verifyNotEmpty(j_files, sprintf('Task %s must export Output/data_*.json', task_ids{t}));
                data_jsons{t} = fullfile(j_files(1).folder, j_files(1).name);
                dec = jsondecode(fileread(data_jsons{t}));
                testCase.verifyTrue(isfield(dec.results, 'weak_rank'), 'data_*.json must contain weak_rank');
                testCase.verifyTrue(isfield(dec.results, 'final_bootstrap_weak_ranks'), ...
                    'data_*.json must contain final_bootstrap_weak_ranks');
                testCase.verifyNotEmpty(dir(fullfile(ranking_dirs{t}, 'Output', 'results_*.csv')));

                % Verify isolated per-task Ranking_<ts>.txt exists, is non-empty, and matches layer1.task_log_files
                t_log = fullfile(ranking_dirs{t}, [r_dirs(1).name, '.txt']);
                testCase.verifyTrue(isfile(t_log), sprintf('Task %s must persist Ranking_*.txt inside its folder', task_ids{t}));
                testCase.verifyEqual(res_e2e.meta.layer1.task_log_files{t}, t_log);
                t_log_txt = fileread(t_log);
                testCase.verifyTrue(contains(t_log_txt, lang.run_ranking.header), ...
                    sprintf('Task %s Ranking_*.txt must contain per-task ranking log content', task_ids{t}));
            end

            % Verify all Layer-2 CSVs, JSON, Config, Diary (not truncated!), 4 PNGs & 4-Page PDF
            testCase.verifyTrue(isfile(files_e2e.summary_csv));
            testCase.verifyTrue(isfile(files_e2e.tasks_csv));
            testCase.verifyTrue(isfile(files_e2e.dominance_csv));
            testCase.verifyTrue(isfile(files_e2e.data_json));
            testCase.verifyTrue(isfile(files_e2e.config_json));
            testCase.verifyTrue(isfile(files_e2e.summary_png));
            testCase.verifyTrue(isfile(files_e2e.summary_top_png));
            testCase.verifyTrue(isfile(files_e2e.profile_png));
            testCase.verifyTrue(isfile(files_e2e.diagnostics_png));
            testCase.verifyTrue(isfile(files_e2e.dominance_png));
            testCase.verifyTrue(isfile(files_e2e.report_pdf));
            testCase.verifyTrue(isfile(files_e2e.log_file));

            testCase.verifyTrue(contains(e2e_txt, lang.multitask.header), ...
                'MultiTask console output must contain initial header');
            testCase.verifyTrue(contains(e2e_txt, 'Total multi-task execution time:'), ...
                'MultiTask console output must remain complete through final timing line');
            testCase.verifyFalse(contains(e2e_txt, lang.run_ranking.header), ...
                'Outer MultiTask stream must not include verbose per-task HERA.run_ranking logs');

            mt_json = jsondecode(fileread(files_e2e.data_json));
            testCase.verifyEqual(mt_json.meta.scope, 'fixed_tasks');
            testCase.verifyEqual(numel(mt_json.summary), 4);
            testCase.verifyEqual(numel(mt_json.tasks), 3);
            testCase.verifyFalse(isfield(mt_json, 'boot_scores'), ...
                'JSON archive must omit heavy raw boot_scores matrix');

            % Smoke-check remaining 3 themes on all 4 plot functions (no errors, valid handles)
            for th = {'light', 'dark', 'colourblind light'}
                st = HERA.design(th{1}, res_e2e.meta.n_models, false);
                h1 = HERA.plot.multitask_summary(res_e2e, st, lang, '', '', '');
                h2 = HERA.plot.multitask_profile(res_e2e, st, lang, '', '');
                h3 = HERA.plot.multitask_diagnostics(res_e2e, st, lang, '', '');
                h4 = HERA.plot.multitask_dominance(res_e2e, st, lang, '', '');
                testCase.verifyTrue(isgraphics(h1) && isgraphics(h2) && isgraphics(h3) && isgraphics(h4));
                close([h1, h2, h3, h4]);
            end

            %% 2. Zero-Recompute Reload (Ranking_* Dir + Direct data_*.json) -> 100% Bit-Identity
            out_zr = fullfile(tempDir, 'zr_out');
            zr_cfg = struct('multitaskConfig', struct( ...
                'mode', 'additive', ...
                'rank_source', 'auto', ...
                'B_agg', 200, ...
                'ci_level', 0.95, ...
                'missing_models', 'strict', ...
                'collapse_rank_drop', 2, ...
                'reproducible', true, ...
                'seed', 123, ...
                'create_reports', false, ...
                'quiet_mode', true, ...
                'output_dir', out_zr, ...
                'tasks', {{ ...
                    struct('name', 'Organ_Liver', 'result_path', ranking_dirs{1}), ...
                    struct('name', 'Organ_Brain', 'result_path', data_jsons{2}), ...
                    struct('name', 'Organ_Lung',  'result_path', ranking_dirs{3})}}));
            zr_json = fullfile(tempDir, 'multitask_zr.json');
            writelines(string(jsonencode(zr_cfg, 'PrettyPrint', true)), zr_json);

            [res_zr, files_zr] = HERA.test.TestHelper.runQuietPreserveDiary(@() HERA.aggregate_tasks(zr_json));
            testCase.verifyTrue(isfile(files_zr.data_json));
            testCase.verifyEqual(res_zr.scores, res_e2e.scores, 'AbsTol', 1e-15, ...
                'Zero-Recompute scores must be bit-identical to End-to-End');
            testCase.verifyEqual(res_zr.final_rank, res_e2e.final_rank, 'AbsTol', 1e-15);
            testCase.verifyEqual(res_zr.score_ci_lower, res_e2e.score_ci_lower, 'AbsTol', 1e-15);
            testCase.verifyEqual(res_zr.score_ci_upper, res_e2e.score_ci_upper, 'AbsTol', 1e-15);
            testCase.verifyEqual(res_zr.dominance_matrix, res_e2e.dominance_matrix, 'AbsTol', 1e-15);
            testCase.verifyEqual(res_zr.cld_groups, res_e2e.cld_groups);
            testCase.verifyEqual([res_zr.tasks.Resolution_Rate], [res_e2e.tasks.Resolution_Rate], 'AbsTol', 1e-15);
            testCase.verifyEqual(res_zr.meta.loo_stability_pct, res_e2e.meta.loo_stability_pct, 'AbsTol', 1e-15);

            % Verify start_ranking('multitask', json, 'exitOnComplete', false) batch CLI dispatch & guard
            HERA.test.TestHelper.runQuietPreserveDiary(@() HERA.start_ranking('multitask', zr_json, 'exitOnComplete', false));
            testCase.verifyError(@() HERA.test.TestHelper.runQuietPreserveDiary( ...
                @() HERA.start_ranking('multitask', 'bogus_arg', 'exitOnComplete', false)), ...
                'HERA:StartRanking:InvalidMultitaskArg');

            % Verify bare-path Zero-Recompute (infer_name_from_path for Ranking_* & Output/data_*.json) + MixedTaskSources guard
            res_bare = HERA.test.TestHelper.runQuietPreserveDiary(@() HERA.aggregate_tasks(struct( ...
                'B_agg', 200, 'seed', 123, 'quiet_mode', true, 'create_reports', false, ...
                'tasks', {{ranking_dirs{1}, data_jsons{2}, ranking_dirs{3}}})));
            testCase.verifyEqual(res_bare.task_names, {'Organ_Liver', 'Organ_Brain', 'Organ_Lung'}, ...
                'Bare-path zero-recompute must infer task names from Ranking_* and Output/data_*.json paths');
            testCase.verifyEqual(res_bare.scores, res_e2e.scores, 'AbsTol', 1e-15);
            testCase.verifyError(@() HERA.aggregate_tasks(struct( ...
                'quiet_mode', true, 'create_reports', false, ...
                'tasks', {{tasks_e2e{1}, struct('name', 'Organ_Brain', 'result_path', data_jsons{2})}})), ...
                'HERA:MultiTask:MixedTaskSources');

            %% 3. Legacy JSON Fallback (Missing Weak Ranks -> Consistent 'raw' Fallback)
            legacy_json = fullfile(tempDir, 'legacy_task2.json');
            leg_dec = jsondecode(fileread(data_jsons{2}));
            leg_dec.results = rmfield(leg_dec.results, {'weak_rank', 'final_bootstrap_weak_ranks'});
            writelines(string(jsonencode(leg_dec, 'PrettyPrint', true)), legacy_json);

            res_leg = HERA.test.TestHelper.runQuietPreserveDiary(@() HERA.aggregate_tasks(struct( ...
                'B_agg', 200, 'seed', 123, 'quiet_mode', true, 'create_reports', false, ...
                'tasks', {{ ...
                    struct('name', 'Organ_Liver', 'result_path', data_jsons{1}), ...
                    struct('name', 'Organ_Brain', 'result_path', legacy_json), ...
                    struct('name', 'Organ_Lung',  'result_path', data_jsons{3})}})));
            testCase.verifyEqual(res_leg.meta.rank_source_used, 'raw', ...
                'Legacy JSON lacking weak ranks must fall back consistently to raw ranks');
            testCase.verifyNotEmpty(res_leg.meta.warnings);

            %% 3b. In-Memory Workflow + soft_veto Reports & Collapse-Flag Rendering/Export
            % Exercises HERA.aggregate_tasks in-memory path, 3D/cell sig-matrix normalization,
            % soft_veto console/summary collapse formatting, and soft_veto plot branches.
            names5 = {'Model_A', 'Model_B', 'Model_C', 'Model_D', 'Model_E'};
            r_col_mat = [1, 1, 1, 1, 5; 2, 2, 2, 2, 2; 2.5, 2.5, 2, 2, 2; 4, 4, 4, 4, 3; 5, 5, 5, 5, 4];
            in_mem_tasks = cell(1, 5);
            for t = 1:5
                rc = r_col_mat(:, t);
                Wt = (rc < rc');
                if t == 1
                    sig_in = cat(3, Wt, Wt); % Exercise 3D [N x N x M] in-memory stack normalization
                else
                    sig_in = {Wt};           % Exercise cell {1 x M} in-memory normalization
                end
                in_mem_tasks{t} = struct( ...
                    'name', sprintf('Cohort_%d', t), ...
                    'method_names', {names5}, ...
                    'final_rank', rc, ...
                    'weak_rank', rc, ...
                    'final_bootstrap_ranks', repmat(rc, 1, 20), ...
                    'final_bootstrap_weak_ranks', repmat(rc, 1, 20), ...
                    'all_sig_matrices', {sig_in}, ...
                    'ranking_mode', 'M1_M2', ...
                    'n_subjects', 25);
                if t == 1
                    in_mem_tasks{t}.all_sig_matrices = sig_in;
                end
            end
            out_sv = fullfile(tempDir, 'sv_collapse_out');
            warnState2 = warning('off', 'all');
            cleanWarn2 = onCleanup(@() warning(warnState2));
            [sv_txt, res_sv, files_sv] = HERA.test.TestHelper.captureOutputPreserveDiary(@() HERA.aggregate_tasks(struct( ...
                'mode', 'soft_veto', 'B_agg', 200, 'seed', 123, 'collapse_rank_drop', 2, ...
                'create_reports', true, 'plot_theme', 'light', 'quiet_mode', false, ...
                'output_dir', out_sv, 'tasks', {in_mem_tasks})));
            clear cleanWarn2;

            testCase.verifyTrue(any(res_sv.collapse_flag), 'Collapse fixture must flag collapsing Model_A');
            testCase.verifyTrue(isfile(files_sv.summary_png) && isfile(files_sv.report_pdf), ...
                'soft_veto collapse run must generate summary PNG and PDF report');
            testCase.verifyTrue(contains(sv_txt, 'Model_A'), 'soft_veto collapse summary must report flagged model');

            %% 3c. Isolated Per-Task & Outer MultiTask Error Persistence (Pre-Folder, Post-Folder, Strategy A & Layer 2)
            % Exercise real diary flush on error (captured via outer evalc to keep test stdout clean,
            % while verifying direct UTF-8 task error logs and outer error output before diary('off')).
            bad_cfg_task = tasks_e2e{2};
            bad_cfg_task.name = 'Bad_Config_Task';
            bad_cfg_task.ranking_mode = 'INVALID_MODE';
            out_err_pre = fullfile(tempDir, 'err_pre_folder');
            [err_pre_txt, me_pre] = capture_expected_error(@() HERA.aggregate_tasks(struct( ...
                'scheduling_mode', 'serial', 'create_reports', false, 'quiet_mode', true, ...
                'output_dir', out_err_pre, ...
                'task_defaults', struct('manual_B_thr', 10, 'manual_B_ci', 10, 'manual_B_rank', 10, ...
                    'create_reports', false, 'create_csvs', false, 'quiet_mode', true), ...
                'tasks', {{tasks_e2e{1}, bad_cfg_task}})));
            testCase.verifyEqual(me_pre.identifier, 'HERA:MultiTask:TaskFailed');
            testCase.verifyNotEmpty(me_pre.cause, 'TaskFailed must attach underlying Layer-1 MException cause');
            testCase.verifyTrue(contains(err_pre_txt, 'HERA:MultiTask:TaskFailed') && ...
                contains(err_pre_txt, 'HERA:InvalidRankingMode'), ...
                'Outer MultiTask error log stream must record both TaskFailed and root cause');
            testCase.verifyFalse(contains(err_pre_txt, lang.run_ranking.header), ...
                'Outer MultiTask stream must remain free of Task 1 ranking logs on Task 2 abort');
            mt_pre_dirs = dir(fullfile(out_err_pre, 'MultiTask_*'));
            mt_pre_dirs = mt_pre_dirs([mt_pre_dirs.isdir]);
            testCase.verifyNotEmpty(mt_pre_dirs);
            pre_err_files = dir(fullfile(mt_pre_dirs(1).folder, mt_pre_dirs(1).name, 'Tasks', 'Bad_Config_Task', 'Ranking_Error_*.txt'));
            testCase.verifyNotEmpty(pre_err_files, 'Pre-folder Layer-1 setup error must persist Ranking_Error_*.txt in task folder');
            testCase.verifyTrue(contains(fileread(fullfile(pre_err_files(1).folder, pre_err_files(1).name)), 'HERA:InvalidRankingMode'));

            % Post-folder Layer-1 error (setup_environment creates Ranking_* then load_data aborts on missing file)
            bad_data_dir = fullfile(tempDir, 'bad_data_missing');
            mkdir(bad_data_dir);
            bad_data_task = struct('name', 'Missing_CSV_Task', 'folderPath', bad_data_dir, ...
                'fileType', '.csv', 'metric_names', {{'NonExistentMetric'}}, 'ranking_mode', 'M1');
            out_err_post = fullfile(tempDir, 'err_post_folder');
            [err_post_txt, me_post] = capture_expected_error(@() HERA.aggregate_tasks(struct( ...
                'scheduling_mode', 'serial', 'create_reports', false, 'quiet_mode', true, ...
                'output_dir', out_err_post, ...
                'task_defaults', struct('manual_B_thr', 10, 'manual_B_ci', 10, 'manual_B_rank', 10, ...
                    'create_reports', false, 'create_csvs', false, 'quiet_mode', true), ...
                'tasks', {{bad_data_task, tasks_e2e{2}}})));
            testCase.verifyEqual(me_post.identifier, 'HERA:MultiTask:TaskFailed');
            testCase.verifyTrue(contains(err_post_txt, 'HERA:RunRanking:InvalidData'));
            mt_post_dirs = dir(fullfile(out_err_post, 'MultiTask_*'));
            mt_post_dirs = mt_post_dirs([mt_post_dirs.isdir]);
            post_r_dirs = dir(fullfile(mt_post_dirs(1).folder, mt_post_dirs(1).name, 'Tasks', 'Missing_CSV_Task', 'Ranking_*'));
            post_r_dirs = post_r_dirs([post_r_dirs.isdir]);
            testCase.verifyNotEmpty(post_r_dirs);
            post_log = fullfile(post_r_dirs(1).folder, post_r_dirs(1).name, [post_r_dirs(1).name, '.txt']);
            testCase.verifyTrue(isfile(post_log) && contains(fileread(post_log), 'HERA:RunRanking:InvalidData'), ...
                'Post-folder Layer-1 error must be persisted inside Tasks/<id>/Ranking_*/Ranking_*.txt');

            % Strategy A (parallel_tasks) worker error persistence (reuses active pool without restarting)
            if ~isempty(gcp('nocreate'))
                out_err_a = fullfile(tempDir, 'err_strat_a');
                [err_a_txt, me_a] = capture_expected_error(@() HERA.aggregate_tasks(struct( ...
                    'scheduling_mode', 'parallel_tasks', 'num_workers', 'auto', ...
                    'create_reports', false, 'quiet_mode', true, 'output_dir', out_err_a, ...
                    'task_defaults', struct('manual_B_thr', 10, 'manual_B_ci', 10, 'manual_B_rank', 10, ...
                        'create_reports', false, 'create_csvs', false, 'quiet_mode', true), ...
                    'tasks', {{tasks_e2e{2}, bad_cfg_task}})));
                testCase.verifyEqual(me_a.identifier, 'HERA:MultiTask:TaskFailed');
                testCase.verifyNotEmpty(me_a.cause);
                testCase.verifyTrue(contains(err_a_txt, 'HERA:InvalidRankingMode'));
                mt_a_dirs = dir(fullfile(out_err_a, 'MultiTask_*'));
                mt_a_dirs = mt_a_dirs([mt_a_dirs.isdir]);
                a_err_files = dir(fullfile(mt_a_dirs(1).folder, mt_a_dirs(1).name, 'Tasks', 'Bad_Config_Task', 'Ranking_Error_*.txt'));
                testCase.verifyNotEmpty(a_err_files, 'Strategy A worker failure must persist task error log');
            end

            % Layer-2 error after MultiTask_<ts>.txt diary starts (Zero-Recompute missing result_path)
            out_err_l2 = fullfile(tempDir, 'err_layer2');
            [err_l2_txt, me_l2] = capture_expected_error(@() HERA.aggregate_tasks(struct( ...
                'create_reports', false, 'quiet_mode', true, 'output_dir', out_err_l2, ...
                'tasks', {{ ...
                    struct('name', 'Organ_Liver', 'result_path', ranking_dirs{1}), ...
                    struct('name', 'Missing_Run', 'result_path', fullfile(tempDir, 'does_not_exist'))}})));
            testCase.verifyEqual(me_l2.identifier, 'HERA:MultiTask:ResultPathNotFound');
            testCase.verifyTrue(contains(err_l2_txt, 'HERA:MultiTask:ResultPathNotFound'), ...
                'Layer-2 errors must be logged before MultiTask diary closes');

            %% 4. Static en.json Key Integrity Across All New Multi-Task Production Files
            if ~isdeployed
                hera_root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
                mt_files = { ...
                    fullfile(hera_root, 'aggregate_tasks.m'), ...
                    fullfile(hera_root, '+start', 'MultiTaskWizard.m'), ...
                    fullfile(hera_root, '+stats', 'aggregate_tasks.m'), ...
                    fullfile(hera_root, '+stats', 'compute_weak_rank.m'), ...
                    fullfile(hera_root, '+run', 'run_multitask_tasks.m'), ...
                    fullfile(hera_root, '+run', 'load_multitask_inputs.m'), ...
                    fullfile(hera_root, '+run', 'export_multitask.m'), ...
                    fullfile(hera_root, '+plot', 'multitask_summary.m'), ...
                    fullfile(hera_root, '+plot', 'multitask_profile.m'), ...
                    fullfile(hera_root, '+plot', 'multitask_diagnostics.m'), ...
                    fullfile(hera_root, '+plot', 'multitask_dominance.m')};
                for wf = 1:numel(mt_files)
                    src = fileread(mt_files{wf});
                    base_refs = regexp(src, 'lang(?:\.[A-Za-z0-9_]+)+', 'match');
                    lm_refs = strrep(regexp(src, '\<lm(?:\.[A-Za-z0-9_]+)+', 'match'), 'lm.', 'lang.multitask.');
                    refs = unique([base_refs, lm_refs]);
                    for r = 1:numel(refs)
                        parts = strsplit(refs{r}, '.');
                        cur = lang;
                        for p_idx = 2:numel(parts)
                            testCase.verifyTrue(isstruct(cur) && isfield(cur, parts{p_idx}), ...
                                sprintf('Missing en.json key "%s" referenced in %s', refs{r}, mt_files{wf}));
                            cur = cur.(parts{p_idx});
                        end
                    end
                end
            end
        end

        function test_SchedulingStrategies_BitIdentity(testCase, tempDir)
            % Case: Strategy A (parallel_tasks) == Strategy B (parallel_within_task) == Serial Bit-Identity
            % Description: Executes the same 3-task End-to-End benchmark across all 3 scheduling
            %              strategies (without restarting any active pool) and asserts exact bit-identity.

            fprintf('\n[SystemTest] Multi-Task Scheduling Strategies (A vs. B vs. Serial Bit-Identity)...\n');

            [tasks_e2e, ~] = build_three_task_csv_fixture(tempDir);

            base_cfg = struct( ...
                'mode', 'soft_veto', ...
                'B_agg', 200, ...
                'reproducible', true, ...
                'seed', 321, ...
                'task_seed_stride', 1000, ...
                'num_workers', 'auto', ...
                'create_reports', false, ...
                'quiet_mode', true, ...
                'task_defaults', struct( ...
                    'manual_B_thr', 12, ...
                    'manual_B_ci', 12, ...
                    'manual_B_rank', 15, ...
                    'create_reports', false, ...
                    'create_csvs', false, ...
                    'quiet_mode', true), ...
                'tasks', {tasks_e2e});

            cfg_ser = base_cfg;
            cfg_ser.scheduling_mode = 'serial';
            cfg_ser.output_dir = fullfile(tempDir, 'sched_serial');

            cfg_b = base_cfg;
            cfg_b.scheduling_mode = 'parallel_within_task';
            cfg_b.output_dir = fullfile(tempDir, 'sched_strat_b');

            cfg_a = base_cfg;
            cfg_a.scheduling_mode = 'parallel_tasks';
            cfg_a.output_dir = fullfile(tempDir, 'sched_strat_a');

            warnState = warning('off', 'all');
            cleanWarn = onCleanup(@() warning(warnState));
            res_ser = HERA.test.TestHelper.runQuietPreserveDiary(@() HERA.aggregate_tasks(cfg_ser));
            res_b   = HERA.test.TestHelper.runQuietPreserveDiary(@() HERA.aggregate_tasks(cfg_b));
            res_a   = HERA.test.TestHelper.runQuietPreserveDiary(@() HERA.aggregate_tasks(cfg_a));
            clear cleanWarn;

            testCase.verifyEqual(res_ser.meta.layer1.strategy_used, 'serial');
            if res_b.meta.layer1.num_workers > 1
                testCase.verifyEqual(res_b.meta.layer1.strategy_used, 'parallel_within_task');
                testCase.verifyEqual(res_a.meta.layer1.strategy_used, 'parallel_tasks');
            end

            % Assert 100% bit-identity across Serial == Strategy B == Strategy A
            testCase.verifyEqual(res_b.task_ranks, res_ser.task_ranks, 'AbsTol', 1e-15, ...
                'Strategy B task ranks must be bit-identical to Serial');
            testCase.verifyEqual(res_a.task_ranks, res_ser.task_ranks, 'AbsTol', 1e-15, ...
                'Strategy A task ranks must be bit-identical to Serial');
            testCase.verifyEqual(res_b.scores, res_ser.scores, 'AbsTol', 1e-15);
            testCase.verifyEqual(res_a.scores, res_ser.scores, 'AbsTol', 1e-15);
            testCase.verifyEqual(res_b.final_rank, res_ser.final_rank, 'AbsTol', 1e-15);
            testCase.verifyEqual(res_a.final_rank, res_ser.final_rank, 'AbsTol', 1e-15);
            testCase.verifyEqual(res_b.score_ci_lower, res_ser.score_ci_lower, 'AbsTol', 1e-15);
            testCase.verifyEqual(res_a.score_ci_lower, res_ser.score_ci_lower, 'AbsTol', 1e-15);
            testCase.verifyEqual(res_b.score_ci_upper, res_ser.score_ci_upper, 'AbsTol', 1e-15);
            testCase.verifyEqual(res_a.score_ci_upper, res_ser.score_ci_upper, 'AbsTol', 1e-15);
            testCase.verifyEqual(res_b.dominance_matrix, res_ser.dominance_matrix, 'AbsTol', 1e-15);
            testCase.verifyEqual(res_a.dominance_matrix, res_ser.dominance_matrix, 'AbsTol', 1e-15);

            % Assert every strategy persists non-empty per-task Ranking_*.txt logs inside Tasks/<id>/
            for res_cur = {res_ser, res_b, res_a}
                log_list = res_cur{1}.meta.layer1.task_log_files;
                testCase.verifyEqual(numel(log_list), 3);
                for t = 1:3
                    testCase.verifyTrue(isfile(log_list{t}), 'Every strategy must create per-task Ranking_*.txt');
                    info_t = dir(log_list{t});
                    testCase.verifyGreaterThan(info_t(1).bytes, 0, 'Per-task Ranking_*.txt must be non-empty');
                end
            end
        end

    end
end

function [captured_txt, caught_err] = capture_expected_error(fn)
% CAPTURE_EXPECTED_ERROR - Runs a failing callable while preserving outer diary and returning console text + MException.
%
% Inputs:
%   fn           - (function_handle) Zero-argument callable expected to throw an MException.
%
% Outputs:
%   captured_txt - (char) Captured console text emitted prior to and during error logging.
%   caught_err   - (MException or []) Caught exception (empty if fn unexpectedly succeeded).
    [captured_txt, caught_err] = HERA.test.TestHelper.captureOutputPreserveDiary(@() invoke_catch(fn));
end

function err_out = invoke_catch(fn)
% INVOKE_CATCH - Executes fn and returns any thrown MException without unwinding evalc.
    err_out = [];
    try
        fn();
    catch ME
        err_out = ME;
    end
end

function [tasks_e2e, model_names] = build_three_task_csv_fixture(tempDir)
% BUILD_THREE_TASK_CSV_FIXTURE - Creates 3 independent synthetic CSV benchmark folders (M=2, M=1, M=3).
%
% Description:
%   Generates three independent paired metric cohorts with distinct sample sizes (n = 14, 16, 12)
%   and ranking modes ('M1_M2', 'M1', 'M1_M2_M3') where Model_A leads on Organ_Liver and Organ_Brain
%   but collapses to last on Organ_Lung, exercising both additive and soft_veto collapse detection.
%
% Inputs:
%   tempDir     - (char) Temporary test root directory.
%
% Outputs:
%   tasks_e2e   - {1 x 3} cell array of End-to-End Layer-1 task structs.
%   model_names - {1 x 4} cellstr of candidate model names.
    model_names = {'Model_A', 'Model_B', 'Model_C', 'Model_D'};
    s_gen = RandStream('mlfg6331_64', 'Seed', 2027);

    % Task 1 (Liver, M=2, n=14): Model_A > Model_B > Model_C > Model_D
    d1 = fullfile(tempDir, 'task_liver');
    mkdir(d1);
    write_csv_metric(fullfile(d1, 'Dice.csv'), 14, [0.92, 0.85, 0.78, 0.65], 0.02, model_names, s_gen);
    write_csv_metric(fullfile(d1, 'HD95_inv.csv'), 14, [0.90, 0.84, 0.75, 0.62], 0.02, model_names, s_gen);

    % Task 2 (Brain, M=1, n=16): Model_A > Model_B > Model_C > Model_D
    d2 = fullfile(tempDir, 'task_brain');
    mkdir(d2);
    write_csv_metric(fullfile(d2, 'Dice.csv'), 16, [0.91, 0.84, 0.76, 0.64], 0.02, model_names, s_gen);

    % Task 3 (Lung, M=3, n=12): Model_A collapses to last (Model_B > Model_C > Model_D > Model_A)
    d3 = fullfile(tempDir, 'task_lung');
    mkdir(d3);
    write_csv_metric(fullfile(d3, 'Dice.csv'), 12, [0.55, 0.90, 0.82, 0.72], 0.02, model_names, s_gen);
    write_csv_metric(fullfile(d3, 'NSD.csv'), 12, [0.52, 0.88, 0.80, 0.70], 0.02, model_names, s_gen);
    write_csv_metric(fullfile(d3, 'Runtime_inv.csv'), 12, [0.50, 0.87, 0.79, 0.69], 0.02, model_names, s_gen);

    tasks_e2e = { ...
        struct('name', 'Organ_Liver', 'folderPath', d1, 'fileType', '.csv', ...
               'metric_names', {{'Dice', 'HD95_inv'}}, 'ranking_mode', 'M1_M2'), ...
        struct('name', 'Organ_Brain', 'folderPath', d2, 'fileType', '.csv', ...
               'metric_names', {{'Dice'}}, 'ranking_mode', 'M1'), ...
        struct('name', 'Organ_Lung',  'folderPath', d3, 'fileType', '.csv', ...
               'metric_names', {{'Dice', 'NSD', 'Runtime_inv'}}, 'ranking_mode', 'M1_M2_M3')};
end

function write_csv_metric(filepath, n_subj, means, sd, model_names, s_gen)
% WRITE_CSV_METRIC - Writes one deterministic synthetic HERA metric CSV table.
%
% Inputs:
%   filepath    - (char) Destination CSV file path.
%   n_subj      - (double) Number of paired subject rows.
%   means       - [1 x N] target mean performance per model.
%   sd          - (double) Gaussian noise standard deviation.
%   model_names - {1 x N} column header labels.
%   s_gen       - (RandStream) Deterministic RNG stream for reproducible fixtures.
%
% Outputs:
%   None (writes CSV file with leading Subject_ID column to disk).
    ids = string(arrayfun(@(k) sprintf('P%03d', k), 1:n_subj, 'UniformOutput', false)');
    mat = means + sd * randn(s_gen, n_subj, numel(means));
    T = [table(ids, 'VariableNames', {'Subject_ID'}), array2table(mat, 'VariableNames', model_names)];
    writetable(T, filepath);
end
