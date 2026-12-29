function run_unit_test(log_path_or_mode, options)
% RUN_UNIT_TEST - Comprehensive Scientific Validation Suite for the HERA Ranking.
%
% Syntax:
%   HERA.run_unit_test()                                      1. Auto-Log Mode (Default)
%   HERA.run_unit_test('interactive')                         2. Interactive Mode (Select Folder)
%   HERA.run_unit_test('path/to/custom/log/folder')           3. Custom Log Path Mode
%   HERA.run_unit_test('path/to/logs', 'CollectCoverage', true) 4. Custom Log Path + Code Coverage
%   HERA.run_unit_test(CollectCoverage=true)                  5. Auto-Log Mode + Code Coverage (R2021a+)
%
% Description:
%   This function serves as the master runner for the HERA validation framework.
%   It employs a Clean Code Delegation Architecture to execute:
%     1. Unit Tests (Component Validation)
%     2. Statistical Tests (Statistical Kernel Verification for hybrid algorithm switching)
%     3. Scientific Tests (Algorithm Accuracy, Robustness, Logic)
%     4. System Tests (End-to-End Pipeline & Usage Modes)
%
%   Architecture:
%     - Controller: +HERA/run_unit_test.m
%     - Subcontroller for unit tests: +HERA/+test/UnitTests.m
%     - Unit Test Modules: +HERA/+test/+unit/*.m
%     - Subcontroller for statistical tests: +HERA/+test/StatsTests.m
%     - Statistical Test Modules: +HERA/+test/+stats/*.m
%     - Subcontroller for scientific tests: +HERA/+test/ScientificSuite.m
%     - Scientific Test Cases: +HERA/+test/+cases/*.m
%     - Subcontroller for system tests: +HERA/+test/SystemTests.m
%     - System Test Modules: +HERA/+test/+system/*.m
%
% Workflow:
%   1. Environment Validation (Dependencies, Version)
%   2. Logging Setup (Diary persistence)
%   3. Parallel Pool Initialization
%   4. Test Suite Execution (via matlab.unittest, with optional native Code Coverage)
%   5. Summary Reporting
%
% Inputs:
%   log_path_or_mode - (Optional) "interactive" or path to custom log folder.
%   CollectCoverage  - (Optional Name-Value, logical, default: false) When true and
%                      running in non-deployed MATLAB (R2022a+), collects statement
%                      coverage for production +HERA source files (excluding +test,
%                      run_unit_test.m, and Contents.m) and writes both Cobertura XML
%                      (coverage.xml) and an interactive HTML report (coverage_html/).
%
% Author: Lukas von Erdmannsdorff

arguments
    log_path_or_mode (1,1) string = ""
    options.CollectCoverage (1,1) logical = false
end

    import HERA.test.TestHelper
    import matlab.unittest.TestSuite
    import matlab.unittest.TestRunner
    import matlab.unittest.plugins.TestReportPlugin
    
    clc;
    fprintf('===============================================\n');
    fprintf('Scientific Validation and Testing Unit for HERA\n');
    fprintf('===============================================\n');
    
    % Display Version Info if available
    try
        v = HERA.get_version();
        fprintf('HERA Version: %s\n', v);
    catch
        fprintf('HERA Version: Unknown (get_version failed)\n');
    end
    fprintf('\n');

    %% 1. Dependency Check
    % Ensure all required toolboxes are present before starting expensive tests (skip in deployed Runtime).
    if ~isdeployed
        required_toolboxes = {'Statistics and Machine Learning Toolbox', 'Parallel Computing Toolbox'};
        installed_ver = ver;
        installed_toolboxes = {installed_ver.Name};
        missing_toolboxes = required_toolboxes(~ismember(required_toolboxes, installed_toolboxes));
        
        if ~isempty(missing_toolboxes)
            error_msg = sprintf('HERA requires the following missing toolboxes:\n');
            for i = 1:length(missing_toolboxes)
                error_msg = sprintf('%s - %s\n', error_msg, missing_toolboxes{i});
            end
            error('HERA:RunUnitTest:MissingToolboxes', '%s\nPlease install them via the Add-On Explorer.', error_msg);
        else
            fprintf('[System] All dependencies verified.\n');
        end
    end

    %% 2. Setup Logging
    % Handle arguments for custom path before creating ~/Documents/HERA_Ranking_Logs as a side effect.
    if log_path_or_mode ~= ""
        if strcmpi(log_path_or_mode, 'interactive')
            % Detect headless sessions without usejava('desktop') so JVM-free Standalone Runtime (-R -nojvm) GUI dialogs still work.
            is_headless_gui = batchStartupOptionUsed || ~feature('ShowFigureWindows') || (~ispc && ~ismac && isempty(getenv('DISPLAY')));
            if is_headless_gui
                error('HERA:RunUnitTest:InteractiveNotSupported', ...
                    'Interactive log folder selection is unavailable in headless mode. Provide an explicit logPath.');
            end
            selected_dir = uigetdir(pwd, 'Select Log Folder');
            if ~isequal(selected_dir, 0)
                log_folder = selected_dir;
                path_source = 'Interactive';
            else
                [log_folder, path_source] = TestHelper.get_writable_log_path();
            end
        else
            custom_dir = char(log_path_or_mode);
            if ~exist(custom_dir, 'dir')
                [mk_ok, mk_msg] = mkdir(custom_dir);
                if ~mk_ok
                    error('HERA:RunUnitTest:InvalidLogPath', 'Failed to create log directory "%s": %s', custom_dir, mk_msg);
                end
            end
            log_folder = custom_dir;
            path_source = 'Custom Path';
        end
    else
        [log_folder, path_source] = TestHelper.get_writable_log_path();
    end

    timestamp_str = string(datetime('now'), 'yyyyMMdd_HHmmss');
    log_filename = "HERA_Validation_" + timestamp_str + ".txt";
    log_path = fullfile(log_folder, log_filename);
    
    if exist(log_path, 'file'), delete(log_path); end
    diary(char(log_path));
    cleanUpEnv = onCleanup(@() cleanup_test_runner());
    
    fprintf('Log File: %s (%s)\n', log_path, path_source);
    
    %% 3. Start Parallel Pool
    pool = gcp('nocreate');
    if isempty(pool)
        try
            fprintf('[System] Starting Parallel Pool...\n');
            % SpmdEnabled=false reduces overhead since HERA only uses parfor.
            parpool('local', 'SpmdEnabled', false);
        catch
            fprintf('WARNING: Parallel Pool failed to start. Running serially.\n');
        end
    else
        fprintf('[System] Parallel Pool active: %d workers.\n', pool.NumWorkers);
    end
    
    %% 4. Execution
    fprintf('\nRunning Test Suites...\n');
    
    try
        % Combine suites
        suite = [TestSuite.fromClass(?HERA.test.UnitTests), ...
                 TestSuite.fromClass(?HERA.test.StatsTests), ...
                 TestSuite.fromClass(?HERA.test.ScientificSuite), ...
                 TestSuite.fromClass(?HERA.test.SystemTests)];

        runner = TestRunner.withTextOutput;
        
        % Add JUnit XML Plugin for CI integration
        xmlFile = fullfile(log_folder, 'testResults.xml');
        runner.addPlugin(matlab.unittest.plugins.XMLPlugin.producingJUnitFormat(xmlFile));

        % Optional Native MATLAB Code Coverage (guarded against deployed standalone runtime)
        if options.CollectCoverage
            if isdeployed
                fprintf('[System] Code coverage skipped in compiled standalone runtime.\n');
            else
                % Collect production .m files under +HERA, excluding test suites, runner, and Contents.m
                hera_pkg_dir = fileparts(mfilename('fullpath'));
                all_m_files = dir(fullfile(hera_pkg_dir, '**', '*.m'));
                src_paths = string({all_m_files.folder}) + filesep + string({all_m_files.name});
                test_segment = string([filesep '+test' filesep]);
                is_excluded = contains(src_paths, test_segment) | ...
                    endsWith(src_paths, string([filesep 'run_unit_test.m'])) | ...
                    endsWith(src_paths, string([filesep 'Contents.m']));
                source_files = sort(src_paths(~is_excluded));

                if ~isempty(source_files)
                    coberturaFile = fullfile(log_folder, 'coverage.xml');
                    htmlDir = fullfile(log_folder, 'coverage_html');
                    if isfile(coberturaFile), delete(coberturaFile); end
                    if isfolder(htmlDir), rmdir(htmlDir, 's'); end
                    mkdir(htmlDir);

                    % Single plugin producing both Cobertura XML (CI) and interactive HTML report (R2022a+)
                    cov_formats = [ ...
                        matlab.unittest.plugins.codecoverage.CoberturaFormat(coberturaFile), ...
                        matlab.unittest.plugins.codecoverage.CoverageReport(htmlDir)];
                    runner.addPlugin(matlab.unittest.plugins.CodeCoveragePlugin.forFile( ...
                        source_files, 'Producing', cov_formats));
                    fprintf('[System] Code coverage enabled for %d production files (Cobertura XML + HTML report).\n', ...
                        numel(source_files));
                end
            end
        end

        result = runner.run(suite);

        %% 5. Summary
        fprintf('\nTest Results Summary:\n');
        disp(table(result));
        
        % Check for failures and propagate error to caller (critical for CI)
        if any([result.Failed]) || any([result.Incomplete])
             error('HERA:TestsFailed', 'One or more tests failed or were incomplete.');
        end

    catch ME
        fprintf('\nCRITICAL ERROR during Test Execution:\n%s\n', ME.message);
        fprintf('Stack Trace:\n');
        for k = 1:length(ME.stack)
            fprintf('  File: %s, Line: %d, Name: %s\n', ME.stack(k).file, ME.stack(k).line, ME.stack(k).name);
        end
        % Re-throw to ensure the wrapper script sees the failure
        rethrow(ME);
    end
    % cleanUpEnv (onCleanup) closes diary and shuts down the parallel pool automatically.
end

function cleanup_test_runner()
% CLEANUP_TEST_RUNNER - RAII callback closing the diary and shutting down the active parallel pool.
    % Ensures diary is closed and parallel pool is shut down even on test failure.
    diary off;
    delete(gcp('nocreate'));
end