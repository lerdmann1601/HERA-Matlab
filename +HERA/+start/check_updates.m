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
% Inputs:
%   lang - (struct) Language structure for localized notifications.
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
        
        if isfield(data, 'tag_name')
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
% IS_NEWER_VERSION - SemVer comparison returning true iff latest_str > current_str.
    latest_parts = parse_semver(latest_str);
    current_parts = parse_semver(current_str);
    if isempty(latest_parts) || isempty(current_parts)
        tf = ~strcmp(latest_str, current_str);
        return;
    end
    len = max(numel(latest_parts), numel(current_parts));
    latest_parts(end+1:len) = 0;
    current_parts(end+1:len) = 0;
    for k = 1:len
        if latest_parts(k) > current_parts(k)
            tf = true;
            return;
        elseif latest_parts(k) < current_parts(k)
            tf = false;
            return;
        end
    end
    tf = false;
end

function parts = parse_semver(ver_str)
    tok = regexp(ver_str, 'v?(\d+(?:\.\d+)*)', 'tokens', 'once');
    if isempty(tok)
        parts = [];
        return;
    end
    parts = str2double(strsplit(tok{1}, '.'));
    if any(isnan(parts))
        parts = [];
    end
end
