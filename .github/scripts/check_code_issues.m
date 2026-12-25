function check_code_issues()
% CHECK_CODE_ISSUES - Static MATLAB Code Analyzer quality gate for HERA CI.
%
% Syntax:
%   check_code_issues()
%   matlab -batch "run('.github/scripts/check_code_issues.m')"
%
% Description:
%   Runs MATLAB's built-in static analyzer (codeIssues) across the entire +HERA
%   package and the CI test entry point (tests/run_HERA_tests.m). Writes a
%   machine-readable JSON summary to tests/logs/code_issues.json for the
%   GitHub Actions Job Summary, emits GitHub workflow annotations on issues,
%   and exits with a non-zero status code if any error or warning is detected.
%
% Inputs:
%   None
%
% Outputs:
%   Writes tests/logs/code_issues.json; exits non-zero in batch mode on issues.
%
% Author: Lukas von Erdmannsdorff

    %% 1. Resolve Project Paths
    script_dir = fileparts(mfilename('fullpath'));
    project_root = fileparts(fileparts(script_dir));
    log_dir = fullfile(project_root, 'tests', 'logs');
    if ~exist(log_dir, 'dir')
        mkdir(log_dir);
    end

    is_ci = ~isempty(getenv('GITHUB_ACTIONS'));
    targets = {fullfile(project_root, '+HERA'), fullfile(project_root, 'tests', 'run_HERA_tests.m')};

    fprintf('===============================================\n');
    fprintf('HERA Static Code Analysis Gate (codeIssues)\n');
    fprintf('===============================================\n');

    %% 2. Run MATLAB Code Analyzer
    try
        ci = codeIssues(targets);
    catch ME
        fprintf('FAILURE: codeIssues execution failed: %s\n', ME.message);
        if ~usejava('desktop')
            exit(1);
        else
            rethrow(ME);
        end
    end

    issues_tbl = ci.Issues;
    num_files = numel(ci.Files);
    num_suppressed = height(ci.SuppressedIssues);
    num_total = height(issues_tbl);

    error_count = 0;
    warning_count = 0;
    info_count = 0;
    issue_records = cell(num_total, 1);

    root_prefix = [project_root filesep];
    for k = 1:num_total
        sev = lower(char(string(issues_tbl.Severity(k))));
        switch sev
            case 'error'
                error_count = error_count + 1;
            case 'warning'
                warning_count = warning_count + 1;
            otherwise
                info_count = info_count + 1;
        end

        full_path = char(string(issues_tbl.FullFilename(k)));
        if startsWith(full_path, root_prefix)
            rel_path = strrep(full_path(strlength(root_prefix) + 1:end), '\', '/');
        else
            rel_path = strrep(full_path, '\', '/');
        end
        line_num = double(issues_tbl.LineStart(k));
        check_id = char(string(issues_tbl.CheckID(k)));
        desc = char(string(issues_tbl.Description(k)));

        issue_records{k} = struct( ...
            'file', rel_path, ...
            'line', line_num, ...
            'severity', sev, ...
            'check_id', check_id, ...
            'description', desc);

        fprintf('[%s] %s:%d (%s) - %s\n', upper(sev), rel_path, line_num, check_id, desc);
        if is_ci
            if strcmp(sev, 'error') || strcmp(sev, 'warning')
                fprintf('::error file=%s,line=%d::[%s] %s\n', rel_path, line_num, check_id, desc);
            else
                fprintf('::notice file=%s,line=%d::[%s] %s\n', rel_path, line_num, check_id, desc);
            end
        end
    end

    %% 3. Persist JSON Summary for CI Job Summary
    summary = struct();
    summary.release = char(string(ci.Release));
    summary.file_count = num_files;
    summary.total_issues = num_total;
    summary.error_count = error_count;
    summary.warning_count = warning_count;
    summary.info_count = info_count;
    summary.suppressed_count = num_suppressed;
    summary.passed = (error_count == 0 && warning_count == 0);
    summary.issues = issue_records;

    json_path = fullfile(log_dir, 'code_issues.json');
    fid = fopen(json_path, 'w');
    if fid ~= -1
        clean_fid = onCleanup(@() fclose(fid));
        fprintf(fid, '%s\n', jsonencode(summary, 'PrettyPrint', true));
        clear clean_fid;
    end

    fprintf('\nAnalyzed %d files (%s): %d errors, %d warnings, %d info (%d suppressed).\n', ...
        num_files, summary.release, error_count, warning_count, info_count, num_suppressed);

    %% 4. Enforce Zero-Warning/Zero-Error Gate
    if ~summary.passed
        msg = sprintf('Static analysis gate failed: %d error(s), %d warning(s) detected.', error_count, warning_count);
        fprintf('FAILURE: %s\n', msg);
        if ~usejava('desktop')
            exit(1);
        else
            error('HERA:CodeIssuesFailed', '%s', msg);
        end
    end

    fprintf('SUCCESS: Zero static analysis errors or warnings found.\n');
end
