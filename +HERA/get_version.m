function version_str = get_version()
% GET_VERSION - Retrieves the current version of the HERA toolbox.
%
% Syntax:
%   version_str = HERA.get_version()
%
% Description:
%   Attempts to retrieve the latest release tag from the Git repository using 'git describe --tags --abbrev=0'.
%   This ensures consistent release version labeling across deployments and outputs.
%
%   If the Git command fails (e.g., Git not installed, not a repository, 
%   or no tags found), it falls back to defined default version. 
%   The fallback version is currently defined as 'v1.6.0'. 
%   Please make sure to update this version if a new tag is created!
%
% Workflow:
%   1. Return fallback_version immediately inside deployed standalone/Python runtimes.
%   2. Otherwise query the latest Git tag at the HERA package root, falling back safely on error.
%
% Outputs:
%   version_str - (char) The version string (e.g., 'v1.6.0').
%
% Author: Lukas von Erdmannsdorff

    % Default fallback version used if dynamic retrieval fails or in deployed builds
    fallback_version = 'v1.6.0';

    % Deployed standalone/Python packages must never query git in the user's working directory
    if isdeployed
        version_str = fallback_version;
        return;
    end

    try
        % Attempt to run git describe against the HERA installation directory (not user's pwd).
        % We use '2>&1' to redirect stderr to stdout.
        % This prevents Git error messages (like "fatal: not a git repository") from appearing in the
        % MATLAB Command Window and allows us to handle them logic-wise.
        hera_root = fileparts(fileparts(mfilename('fullpath')));
        % Only query git when hera_root itself is a git repository so installs inside a user's
        % enclosing repo never inherit an unrelated parent Git tag.
        if ~exist(fullfile(hera_root, '.git'), 'dir') && ~isfile(fullfile(hera_root, '.git'))
            version_str = fallback_version;
            return;
        end
        cmd = sprintf('git -C "%s" describe --tags --abbrev=0 2>&1', hera_root);
        [status, cmdout] = system(cmd);
        
        % Check if the command was successful (status 0) and outcome is valid
        trimmed_out = strtrim(cmdout);
        if status == 0 && ~isempty(trimmed_out)
            version_str = trimmed_out;
        else
            % Fallback if Git returns non-zero status or empty output
            version_str = fallback_version;
        end
    catch
        % Fallback if the system command itself fails (e.g., permissions)
        version_str = fallback_version;
    end
end
