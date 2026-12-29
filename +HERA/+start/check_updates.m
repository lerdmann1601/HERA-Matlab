function check_updates(lang)
% CHECK_UPDATES - Verifies if a new HERA version is available on GitHub.
%
% Syntax:
%   HERA.start.check_updates(lang)
%
% Description:
%   Queries the GitHub API for the latest release tag and compares it with the local version. 
%   Notifies the user in the console if an update exists.
%   It runs only once per session, skips on clusters, and never blocks due to a 2-second timeout.
%
% Workflow:
%   1. Guard against repeat checks, worker/batch contexts, CI environments, and opt-out env vars.
%   2. Query GitHub latest release tag with a strict 2-second timeout and compare via SemVer.
%   3. Print a localized notice when latest > current, silently ignoring all network/API errors.
%
% Inputs:
%   lang - (struct) Language structure for localized notifications.
%
% Outputs:
%   None (prints localized notice to console when a newer release exists).
%
% Author: Lukas von Erdmannsdorff

    % 1. Persistent flag to prevent multiple checks in one session
    persistent hasChecked;
    if ~isempty(hasChecked) && hasChecked
        return;
    end
    hasChecked = true;

    % 2. Safety Checks: Skip if not appropriate
    % Skip if we are running as a parallel worker or in a batch job to avoid overhead
    try
        if ~isempty(getCurrentWorker()) || ~isempty(getCurrentJob())
            return;
        end
    catch
        % Parallel Computing Toolbox not installed or configured
    end

    % Check if we are in a CI/CD environment or user opted out of update notifications
    if ~isempty(getenv('GITHUB_ACTIONS')) || ~isempty(getenv('HERA_NO_UPDATE_CHECK'))
        return;
    end

    % 3. Check for Internet and Fetch Latest Version
    try
        % Define GitHub API URL
        url = 'https://api.github.com/repos/lerdmann1601/HERA-Matlab/releases/latest';
        
        % Set a strict timeout to ensure we never block the user
        options = weboptions('Timeout', 2); 
        
        % Fetch JSON
        data = webread(url, options);
        
        if isstruct(data) && isscalar(data) && isfield(data, 'tag_name')
            latest_version = strtrim(char(data.tag_name));
            current_version = strtrim(char(HERA.get_version()));
            
            % Compare semantic versions (notify only when latest > current)
            if is_newer_version(latest_version, current_version)
                fprintf('\n--------------------------------------------------\n');
                fprintf('  %s\n', lang.update_check.notice);
                fprintf('  %s\n', sprintf(lang.update_check.current, current_version, latest_version));
                fprintf('  %s\n', lang.update_check.download);
                fprintf('--------------------------------------------------\n\n');
            end
        end
    catch
        % Silently fail on network issues, timeouts, or API limits.
        % The update check is a "nice-to-have" and should never cause an error.
    end
end

function tf = is_newer_version(latest_str, current_str)
% IS_NEWER_VERSION - SemVer 2.0.0 comparison returning true iff latest_str > current_str.
%
% Inputs:
%   latest_str  - (char) Latest release tag fetched from GitHub.
%   current_str - (char) Local HERA toolbox version string.
%
% Outputs:
%   tf          - (logical) True strictly when latest_str represents a newer version.
    [latest_parts, latest_pre] = parse_semver(latest_str);
    [current_parts, current_pre] = parse_semver(current_str);
    if isempty(latest_parts) || isempty(current_parts)
        % Fall back to string inequality for non-SemVer custom tags.
        tf = ~strcmp(latest_str, current_str);
        return;
    end
    len = max(numel(latest_parts), numel(current_parts));
    % Zero-pad shorter tuples (e.g., v1.4 vs v1.4.0) to prevent false mismatch alerts.
    latest_parts(end+1:len) = 0;
    current_parts(end+1:len) = 0;
    % Strict '>' ensures dev/pre-release versions ahead of the latest tag never trigger downgrade prompts.
    for k = 1:len
        if latest_parts(k) > current_parts(k)
            tf = true;
            return;
        elseif latest_parts(k) < current_parts(k)
            tf = false;
            return;
        end
    end
    % SemVer 2.0.0 §11: equal numeric tuples compare prerelease tags (stable > prerelease).
    if isempty(latest_pre) && ~isempty(current_pre)
        tf = true;
    elseif ~isempty(latest_pre) && ~isempty(current_pre)
        tf = compare_prerelease(latest_pre, current_pre) > 0;
    else
        tf = false;
    end
end

function cmp = compare_prerelease(pre_a, pre_b)
% COMPARE_PRERELEASE - Compares dot-separated SemVer prerelease identifiers (>0 if pre_a > pre_b).
    toks_a = strsplit(pre_a, '.');
    toks_b = strsplit(pre_b, '.');
    n_min = min(numel(toks_a), numel(toks_b));
    for k = 1:n_min
        a = toks_a{k};
        b = toks_b{k};
        if strcmp(a, b), continue; end
        a_num = ~isempty(regexp(a, '^\d+$', 'once'));
        b_num = ~isempty(regexp(b, '^\d+$', 'once'));
        if a_num && b_num
            cmp = sign(str2double(a) - str2double(b));
        elseif a_num
            cmp = -1;
        elseif b_num
            cmp = 1;
        else
            cmp = sign(double(issorted({b, a})) * 2 - 1);
        end
        return;
    end
    cmp = sign(numel(toks_a) - numel(toks_b));
end

function [parts, prerelease] = parse_semver(ver_str)
% PARSE_SEMVER - Parses anchored SemVer numeric tuple and optional prerelease tag.
%
% Inputs:
%   ver_str    - (char) Version tag (e.g., 'v1.6.0' or '1.6.0-rc1').
%
% Outputs:
%   parts      - (double row vector) Parsed numeric components, or [] if unparseable.
%   prerelease - (char) Optional prerelease identifier without leading '-', or ''.
    prerelease = '';
    tok = regexp(strtrim(char(ver_str)), '^[vV]?(\d+(?:\.\d+)*)(?:-([0-9A-Za-z.-]+))?(?:\+[0-9A-Za-z.-]+)?$', 'tokens', 'once');
    if isempty(tok)
        parts = [];
        return;
    end
    parts = str2double(strsplit(tok{1}, '.'));
    if any(isnan(parts))
        parts = [];
        return;
    end
    if numel(tok) >= 2 && ~isempty(tok{2})
        prerelease = tok{2};
    end
end
