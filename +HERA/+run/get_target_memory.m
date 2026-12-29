function [target_mem, ram_gb, status_msg] = get_target_memory(config)
% GET_TARGET_MEMORY - Automatically calculates the target memory for HERA.
%
% Syntax:
%   [target_mem, ram_gb, status_msg] = HERA.run.get_target_memory()
%   [target_mem, ram_gb, status_msg] = HERA.run.get_target_memory(config)
%
% Description:
%   Determines the available physical RAM on the system (including Linux cgroup
%   v1/v2 container limits for Docker/Kubernetes/Slurm environments) and calculates
%   an optimal 'target_memory' value for HERA's batch processing.
%   The default formula is: target_memory = RAM_GB * mem_per_gb_ram (default: 25),
%   bounded below by min_target_memory (default: 200 MB).
%   (Example: 16 GB -> 400 MB target).
%
% Workflow:
%   1. Resolve customizable RAM heuristic parameters (mem_per_gb_ram, min_target_memory).
%   2. Query host physical RAM per OS and cap by Linux cgroup v2/v1 limit when containerized.
%   3. Compute rounded target memory with minimum safety floor (or fall back safely on error).
%
% Inputs:
%   config     - (struct, optional) Configuration struct optionally containing:
%                .system.mem_per_gb_ram    (default: 25 MB per GB RAM)
%                .system.min_target_memory (default: 200 MB floor)
%
% Outputs:
%   target_mem - (double) Calculated target memory in MB.
%   ram_gb     - (double) Detected effective System/Container RAM in GB (or NaN if failed).
%   status_msg - (string) Technical status message (empty if success).
%
% Author: Lukas von Erdmannsdorff

    % 1. Resolve customizable heuristic parameters with safe defaults
    mem_per_gb = 25;
    min_mem = 200;
    if nargin >= 1 && isstruct(config) && isfield(config, 'system') && isstruct(config.system)
        if isfield(config.system, 'mem_per_gb_ram') && ~isempty(config.system.mem_per_gb_ram) ...
                && isnumeric(config.system.mem_per_gb_ram) && isfinite(config.system.mem_per_gb_ram(1)) ...
                && config.system.mem_per_gb_ram(1) > 0
            mem_per_gb = double(config.system.mem_per_gb_ram(1));
        end
        if isfield(config.system, 'min_target_memory') && ~isempty(config.system.min_target_memory) ...
                && isnumeric(config.system.min_target_memory) && isfinite(config.system.min_target_memory(1)) ...
                && config.system.min_target_memory(1) > 0
            min_mem = double(config.system.min_target_memory(1));
        end
    end

    status_msg = "";
    ram_gb = NaN;
    
    try
        if ispc
            % Windows: Use MATLAB's built-in memory function
            [~, sysview] = memory;
            ram_bytes = sysview.PhysicalMemory.Total; 
            
        elseif ismac
            % macOS: Use sysctl
            [status, cmdout] = system('sysctl hw.memsize');
            if status == 0
                % cmdout is typically "hw.memsize: 17179869184"
                tokens = regexp(cmdout, '\d+', 'match');
                if ~isempty(tokens)
                    ram_bytes = str2double(tokens{1});
                else
                    error('HERA:System:RamDetectionFailed', 'Could not parse sysctl output.');
                end
            else
                error('HERA:System:RamDetectionFailed', 'sysctl command failed.');
            end
            
        elseif isunix
            % Linux: Read /proc/meminfo for host RAM
            [status, cmdout] = system('grep MemTotal /proc/meminfo');
            if status == 0
                % Output example: "MemTotal:       16393932 kB"
                tokens = regexp(cmdout, '\d+', 'match');
                if ~isempty(tokens)
                    kb_val = str2double(tokens{1});
                    ram_bytes = kb_val * 1024;
                else
                    error('HERA:System:RamDetectionFailed', 'Could not parse /proc/meminfo.');
                end
            else
                error('HERA:System:RamDetectionFailed', 'Could not read /proc/meminfo.');
            end

            % Container/HPC awareness: Cap host RAM by Linux cgroup v2 or v1 memory limit if active
            % Inside Docker/Kubernetes/Slurm, /proc/meminfo reports full physical host RAM, so ignoring
            % the cgroup quota would oversize batches and trigger container OOM-kills.
            cgroup_bytes = detect_linux_cgroup_limit();
            if isfinite(cgroup_bytes) && cgroup_bytes > 0
                ram_bytes = min(ram_bytes, cgroup_bytes);
            end
        else
            error('HERA:System:RamDetectionFailed', 'Unknown operating system.');
        end
        
        % Convert to GB for the formula
        ram_gb = ram_bytes / (1024^3);
        
        % Formula: mem_per_gb MB per GB RAM (Default: 16 GB -> 400 MB, 128 GB -> 3200 MB)
        % ~2.5% of total RAM reserves headroom for MATLAB/JVM, OS buffers, and concurrent workers.
        calc_mem = ram_gb * mem_per_gb;
        
        % Enforce minimum safety floor
        % Prevents excessive micro-batching overhead on low-RAM VMs or failed detections.
        target_mem = max(calc_mem, min_mem);
        
        % Round to nearest integer for cleanliness
        target_mem = round(target_mem);
        
    catch ME
        % Fallback on error (return minimum safe value)
        target_mem = min_mem;
        status_msg = string(ME.message);
    end
end

function cgroup_bytes = detect_linux_cgroup_limit()
% DETECT_LINUX_CGROUP_LIMIT - Reads Linux cgroup v2 or v1 memory limit in bytes (NaN if unlimited/unavailable).
%
% Outputs:
%   cgroup_bytes - (double) Effective container memory limit in bytes, or NaN if unrestricted/unavailable.
    cgroup_bytes = NaN;
    % Sentinel threshold (~1 EiB) to ignore kernel "unlimited" integers (e.g., 9223372036854771712)
    unlimited_threshold = 2^60;
    % Probe cgroup v2 before v1 to avoid reading stale hybrid v1 mounts on modern Linux kernels.
    cgroup_paths = {
        '/sys/fs/cgroup/memory.max', ...                      % cgroup v2
        '/sys/fs/cgroup/memory/memory.limit_in_bytes' ...     % cgroup v1
    };

    for idx = 1:numel(cgroup_paths)
        fp = cgroup_paths{idx};
        if isfile(fp)
            try
                raw_txt = strtrim(fileread(fp));
                % Skip cgroup v2's 'max' sentinel string indicating no configured memory limit.
                if ~isempty(raw_txt) && ~strcmpi(raw_txt, 'max')
                    val = str2double(raw_txt);
                    if isfinite(val) && val > 0 && val < unlimited_threshold
                        cgroup_bytes = val;
                        return;
                    end
                end
            catch
                % Ignore unreadable cgroup files and fall back to host RAM
            end
        end
    end
end
