function build_HERA_matlab()
% BUILD_HERA_MATLAB - Compiles HERA and creates an Installer with auto-runtime download.
%
% Syntax:
%   build_HERA_matlab()
%
% Description:
%   This script automates the deployment process for HERA standalone applications.
%   It performs two main tasks:
%   1.  Compiles the HERA toolbox into a standalone executable (using JVM-free
%       '-R -nojvm' compilation on MATLAB R2025a+ so macOS Apple Silicon users
%       do not require a manual Java Runtime installation).
%   2.  Packages the executable into a web-based installer that automatically downloads the required MATLAB Runtime during installation.
%
% Workflow:
%   1.  Initialization: Detects the project root and sets up output directories.
%   2.  Configuration: Defines build options, including the main entry point and resource folders.
%   3.  Compilation: Builds the standalone application using 'mcc -m -R -nojvm' (R2025a+)
%       or 'compiler.build.standaloneApplication' (earlier releases).
%   4.  Packaging: Creates an installer using 'compiler.package.installer' with 'RuntimeDelivery' set to 'web'.
%
% Inputs:
%   None
%
% Outputs:
%   The compiled application and installer are saved in 'deploy/output/matlab'.
%   Console output indicates build progress and status.
%
% Author: Lukas von Erdmannsdorff

clc
    %% 1. Initialization and Path Detection
    % Determine the project root directory relative to this script.
    % This script is located in <ProjectRoot>/deploy/build_HERA_matlab.m
    
    % Get the full path of this script
    scriptPath = mfilename('fullpath');
    
    % Get the directory containing this script (the 'deploy' folder)
    deployDir = fileparts(scriptPath);
    
    % Get the parent directory (the Project Root)
    projectRoot = fileparts(deployDir);
    
    % Verify that the +HERA package exists in the root and ensure it is on the MATLAB path
    if ~exist(fullfile(projectRoot, '+HERA'), 'dir')
        error('Could not locate +HERA package. Expected at: %s', fullfile(projectRoot, '+HERA'));
    end
    addpath(projectRoot);
    
    % Define and cleanly recreate the output directory to prevent stale artifacts
    outputDir = fullfile(projectRoot, 'deploy', 'output', 'matlab');
    if exist(outputDir, 'dir')
        fprintf('Cleaning previous build directory: %s\n', outputDir);
        rmdir(outputDir, 's');
    end
    mkdir(outputDir);

    % Define Main File
    mainFile = fullfile(projectRoot, '+HERA', 'start_ranking.m');
    
    % Get Version and validate (Strict for CI/CD)
    is_cicd = ~isempty(getenv('GITHUB_ACTIONS'));
    if is_cicd
        version_str = getenv('GITHUB_REF_NAME');
        if isempty(version_str) || ~startsWith(version_str, 'v')
            error('Error: Could not determine a valid version for the build. In CI/CD environments, a Git Tag (e.g., v1.4.11) must be set via GITHUB_REF_NAME.');
        end
    else
        % Local build: Use get_version() helper
        version_str = HERA.get_version();
    end
    fprintf('Detected Version: %s\n', version_str);

    % Define Application Name
    appName = 'HERA_Runtime';

    % Define Resources to Include
    % Note: +HERA package is automatically analyzed by the compiler, 
    % but explicit assets/languages need to be added.
    % Note: Exclude 'assets', 'paper', 'docs', 'data/results', and 'data/utils' to keep the distribution lean.
    additionalFiles = [ ...
        string(fullfile(projectRoot, '+HERA', 'language')) ... 
    ];

    %% 2. Build Configuration
    fprintf('Configuring Build Options...\n');

    % Starting with MATLAB R2025a, MATLAB graphics (figure, exportgraphics) and
    % process-based parallel pools no longer depend on Java. Compiling with '-R -nojvm'
    % removes the external JRE dependency on macOS Apple Silicon (maca64), where
    % MathWorks does not bundle a JRE with the MATLAB Runtime.
    use_nojvm = ~isMATLABReleaseOlderThan('R2025a');

    if ~use_nojvm
        % Legacy fallback (< R2025a): Graphics still require JVM, so use compiler.build directly
        buildOpts = compiler.build.StandaloneApplicationOptions(mainFile);
        buildOpts.ExecutableName = appName;
        buildOpts.OutputDir = outputDir;
        buildOpts.Verbose = true;
        buildOpts.TreatInputsAsNumeric = false; % Keep CLI arguments as text
        buildOpts.AutoDetectDataFiles = 'off';  % Explicitly prevent auto-inclusion of data, results, or utils folders
        buildOpts.AdditionalFiles = additionalFiles;
    end

    %% 3. Compilation and Packaging
    fprintf('========================================\n');
    fprintf('Starting HERA Build for Platform: %s\n', computer);
    fprintf('========================================\n');

    try
        % Step 1: Compile the Application
        fprintf('1. Compiling Application (may take a few minutes)...\n');
        if use_nojvm
            fprintf('   > Building in JVM-free mode (-R -nojvm; removes JRE dependency on Apple Silicon)...\n');
            % Preallocate mcc argument list:
            %   -m          : Standalone application (CLI inputs stay char/string)
            %   -R -nojvm   : Disable JVM at MATLAB Runtime startup
            %   -v          : Verbose output
            %   -X          : Disable automatic data-file detection (matches AutoDetectDataFiles='off')
            %   -o / -d     : Executable name and output directory
            %   -a <path>   : Explicitly include language pack folder(s)
            num_add = numel(additionalFiles);
            mcc_args = cell(1, 9 + 2 * num_add + 1);
            mcc_args(1:9) = {'-m', '-R', '-nojvm', '-v', '-X', '-o', appName, '-d', outputDir};
            for f_idx = 1:num_add
                mcc_args{9 + 2 * f_idx - 1} = '-a';
                mcc_args{9 + 2 * f_idx} = char(additionalFiles(f_idx));
            end
            mcc_args{end} = mainFile;
            mcc(mcc_args{:});
        else
            buildResults = compiler.build.standaloneApplication(buildOpts);
        end
        
        % Step 1.5: Patch run_HERA_Runtime.sh to prevent dyld/ld errors on missing/invalid arguments
        if ismac || isunix
            runScriptPath = fullfile(outputDir, ['run_' appName '.sh']);
            if exist(runScriptPath, 'file')
                fprintf('   > Patching run_HERA_Runtime.sh to add defensive guards...\n');
                scriptContent = fileread(runScriptPath);
                
                % Replace the weak argument check with a more robust one
                % which checks if the provided directory actually contains the MATLAB Runtime
                searchPattern = 'if \[ "x\$1" = "x" \]; then(.*?)else';
                
                % Note: sprintf converts \n into actual newlines; \$0/\$1 escape regexprep backreferences
                replacePattern = sprintf([ ...
                    'if [ "x\\$1" = "x" ] || [ ! -d "\\$1/runtime/%s" ]; then\n' ...
                    '  echo "=========================================="\n' ...
                    '  echo "ERROR: Missing or invalid MATLAB Runtime directory."\n' ...
                    '  echo "Usage: \\$0 <deployedMCRroot> [args]"\n' ...
                    '  echo "------------------------------------------"\n' ...
                    '  echo "If you want to run HERA non-interactively, please provide a JSON config file:"\n' ...
                    '  echo "  \\$0 <deployedMCRroot> configFile path/to/config.json"\n' ...
                    '  echo "For interactive mode, please use the provided HERA_Launcher.command"\n' ...
                    '  echo "=========================================="\n' ...
                    '  exit 1\n' ...
                    'else'], computer('arch'));
                
                patchedContent = regexprep(scriptContent, searchPattern, replacePattern, 'dotall', 'once');
                if strcmp(patchedContent, scriptContent)
                    warning('HERA:Build:PatchNotApplied', 'Could not locate argument-check anchor in %s.', runScriptPath);
                else
                    fid = fopen(runScriptPath, 'w', 'n', 'UTF-8');
                    if fid == -1
                        error('HERA:Build:FileOpenFailed', 'Could not open %s for writing.', runScriptPath);
                    end
                    fprintf(fid, '%s', patchedContent);
                    fclose(fid);
                end
            end
        end
        
        % Step 2: Create the Installer (Packaging)
        fprintf('2. Creating Installer with Auto-Runtime Download...\n');
        
        % Use Name-Value pairs directly to avoid potential object handling issues
        installerName = [appName '_Installer_' version_str];
        
        if use_nojvm
            buildResultFile = fullfile(outputDir, 'buildresult.json');
            if ~exist(buildResultFile, 'file')
                % Defensive fallback if an R2025a update emits requiredMCRProducts.txt instead of buildresult.json
                buildResultFile = fullfile(outputDir, 'requiredMCRProducts.txt');
            end
            if ismac
                packagedFiles = {fullfile(outputDir, [appName '.app']), ...
                                 fullfile(outputDir, ['run_' appName '.sh'])};
            elseif isunix
                packagedFiles = {fullfile(outputDir, appName), ...
                                 fullfile(outputDir, ['run_' appName '.sh'])};
            else
                packagedFiles = {fullfile(outputDir, [appName '.exe'])};
            end
            compiler.package.installer(packagedFiles, buildResultFile, ...
                'ApplicationName', appName, ...
                'InstallerName', installerName, ...
                'OutputDir', outputDir, ...
                'RuntimeDelivery', 'web');
        else
            compiler.package.installer(buildResults, ...
                'InstallerName', installerName, ...
                'OutputDir', outputDir, ...
                'RuntimeDelivery', 'web');
        end
        
        % Step 3: Copy Launcher Scripts to Output (macOS only)
        if ismac
            fprintf('3. Copying Launcher Scripts...\n');
            launcherSrc = fullfile(projectRoot, 'deploy', 'dependencies', 'HERA_Launcher.command');
            launcherDst = fullfile(outputDir, 'HERA_Launcher.command');
            copyfile(launcherSrc, launcherDst);
            % Ensure it is executable
            system(['chmod +x "' launcherDst '"']);

            % Copy Readme from release/macos
            fprintf('   > Copying Readme from deploy...\n');
            readmeSrc = fullfile(projectRoot, 'deploy', 'readme.txt');
            readmeDst = fullfile(outputDir, 'readme.txt');
            copyfile(readmeSrc, readmeDst);
            
            % Apply Ad-Hoc Signature (Mitigate Gatekeeper) to avoid issues with MacOS due to not having a developer license...
            fprintf('   > Applying Ad-Hoc Signature to artifacts...\n');
            
            % Sign the Installer App
            installerAppPath = fullfile(outputDir, [installerName '.app']);
            signCmdApp = sprintf('codesign --force --deep -s - "%s"', installerAppPath);
            [statusApp, cmdoutApp] = system(signCmdApp);
            if statusApp ~= 0
                 fprintf('   Warning: Failed to sign Installer App. Error: %s\n', cmdoutApp);
            else
                 fprintf('   > Signed: %s\n', installerName);
            end
            
            % Sign the Launcher Script
            signCmdLauncher = sprintf('codesign --force --deep -s - "%s"', launcherDst);
            [statusLauncher, cmdoutLauncher] = system(signCmdLauncher);
            if statusLauncher ~= 0
                 fprintf('   Warning: Failed to sign Launcher. Error: %s\n', cmdoutLauncher);
            else
                 fprintf('   > Signed: HERA_Launcher.command\n');
            end
        end
        
        
        % Step 4: Compress Artifacts (ZIP)
        fprintf('4. Compressing Artifacts into ZIP...\n');
        
        % Define Zip Name (e.g., HERA_Runtime_v1.0.1_maci64.zip)
        % Sanitize version string for filename (remove potential illegal chars)
        safe_ver = regexprep(version_str, '[^a-zA-Z0-9_\-\.]', '_');
        zipName = sprintf('%s_%s_%s.zip', appName, safe_ver, computer('arch'));
        
        % Change to output directory to create a clean zip structure (relative paths)
        owd = pwd;
        cd(outputDir);
        cleanupObj = onCleanup(@() cd(owd)); % Ensure we return to original dir
        
        filesToZip = {};
        
        % Add Installer
        if ismac
             filesToZip{end+1} = [installerName '.app'];
             filesToZip{end+1} = 'HERA_Launcher.command';
             filesToZip{end+1} = 'readme.txt';
        elseif ispc
             filesToZip{end+1} = [installerName '.exe'];
        else
             filesToZip{end+1} = [installerName '.install'];
        end
        
        % Create Zip
        zip(zipName, filesToZip);
        
        % Success Message
        fprintf('\n========================================\n');
        fprintf('SUCCESS!\n');
        fprintf('1. Standalone App: %s\n', fullfile(outputDir, appName));
        fprintf('2. Installer:      %s\n', fullfile(outputDir, installerName));
        fprintf('3. ZIP Archive:    %s\n', fullfile(outputDir, zipName));
        if ismac
             fprintf('Includes Launcher: %s\n', fullfile(outputDir, 'HERA_Launcher.command'));
        end
        fprintf('----------------------------------------\n');
        fprintf('Ready for Release! Upload the ZIP file to GitHub.\n');
        fprintf('========================================\n');
        
    catch ME
        % Error Handling
        fprintf('\n========================================\n');
        fprintf('Build Failed:\n%s\n', ME.message);
        fprintf('Stack Trace:\n');
        for k = 1:length(ME.stack)
            fprintf('  File: %s\n  Name: %s\n  Line: %d\n', ME.stack(k).file, ME.stack(k).name, ME.stack(k).line);
        end
        fprintf('========================================\n');
        if exist('buildResults', 'var')
            disp('Build Results:');
            disp(buildResults);
        end
        
        % Rethrow the error so the CI/CD pipeline knows the build failed
        rethrow(ME);
    end
end