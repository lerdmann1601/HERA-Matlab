function [N, modes, scenarios, params, refs, limits, cfg_base, colors, ram_gb] = config(n_sims_per_cond, customConfig)
% CONFIG - Central configuration for the convergence robustness study.
%
% Syntax:
%   [N, modes, sc, params, refs, lim, cfg, col, ram_gb] = HERA.analysis.convergence.config(n_sims_per_cond)
%   [N, modes, sc, params, refs, lim, cfg, col, ram_gb] = HERA.analysis.convergence.config(n_sims_per_cond, customConfig)
%
% Description:
%   This function defines the parameters and configuration for the convergence robustness study. 
%   It ensures that all components (simulate, plot) share the exact same definitions. 
%   Supports dynamic scaling of statistical parameters based on the number of candidates (N).
%
% Workflow:
%   1. Resolve candidate count N, selected modes, and selected methods with range validation.
%   2. Build the 8 canonical Monte Carlo scenarios and apply JSON overrides/subsetting.
%   3. Define Relaxed/Default/Strict parameter sweeps and high-B reference settings.
%   4. Initialize base HERA config, RAM budget, worker count, disjoint RNG offsets, and color mapping.
%
% Inputs:
%   n_sims_per_cond - Not directly used here, but part of the signature for potential dynamic adjustments.
%                     (Note: actively scales scenario_seed_offset = max(10000, round(n_sims_per_cond) * 3) below.)
%   customConfig    - (Optional) Struct loaded from JSON for overriding internal arrays safely.
%                     Supports fields such as:
%                       - `N` (Candidate count, should be between 3 and 15)
%                       - `selected_scenarios` (Array of indices to run, e.g. [1, 3, 5])
%                       - `num_scenarios` (Shortcut: Number of first scenarios to run, 1-8)
%                       - `scenarios` (Array of overrides for n, Step, SD, Base)
%                       - `selected_modes`, `selected_methods`, `refs`, `simulation_seed`, `num_workers`, `system.*`
%                       - `target_memory`
%                       - `bootstrap_seed_offset`
%                       - `scenario_seed_offset`
%                       - `reference_seed_offset`
%                       - `reference_step_offset`
%                       - `modes` (with sub-structs for 'thr', 'bca', 'rnk')
%
% Outputs:
%   N           - Number of datasets/candidates in the scenarios.
%   modes       - Cell array of mode names (e.g., {'Relaxed', 'Default', 'Strict'}).
%   scenarios   - Struct array defining each data scenario (name, n, Dist).
%   params      - Struct containing specific parameter sets for Thr, BCa, Rnk.
%   refs        - Struct defining the high-precision B values for reference calculations.
%   limits      - Struct defining the maximum B limits for the methods.
%   cfg_base    - The standard HERA configuration object initialized with defaults.
%   colors      - RGB matrix for consistent plotting colors.
%   ram_gb      - Detected system RAM in GB.
%
% Author: Lukas von Erdmannsdorff

    if nargin < 2
        customConfig = struct();
    end

    %% 1. General Settings
    N = 6; % Number of datasets/candidates (Default)
    if isfield(customConfig, 'N')
        if ~isnumeric(customConfig.N) || ~isscalar(customConfig.N) || ~isreal(customConfig.N) ...
                || ~isfinite(customConfig.N) || mod(customConfig.N, 1) ~= 0
            error('HERA:Analysis:InvalidConfig', 'Parameter "N" must be a finite real integer scalar.');
        end
        N = double(customConfig.N);
    end
    % Hard constraint: N must be at least 2 for pairs calculation (nchoosek)
    if N < 2
        error('HERA:Analysis:InvalidConfig', 'N must be at least 2 (minimum one pair required). Provided N = %d.', N);
    end
    % Advisory range warnings (only emitted for valid N >= 2)
    if N < 3
        fprintf('Warning: N = %d is below the recommended minimum of 3. Results may be less representative.\n', N);
    elseif N > 15
        fprintf('Warning: N = %d exceeds the recommended maximum of 15.\n', N);
        fprintf('         This will significantly increase computation time and memory usage.\n');
        fprintf('         Note: The Holm-Bonferroni correction becomes extremely strict at this level.\n');
        fprintf('         Please adjust your parameters accordingly.\n');
    end
    
    full_modes = {'Relaxed', 'Default', 'Strict'};
    
    selected_modes = full_modes;
    if isfield(customConfig, 'selected_modes')
        sm_raw = customConfig.selected_modes;
        if ischar(sm_raw)
            input_modes = {strtrim(sm_raw)};
        elseif iscellstr(sm_raw) || isstring(sm_raw)
            input_modes = cellstr(sm_raw(:)');
        else
            error('HERA:Analysis:InvalidConfig', 'Parameter "selected_modes" must be a non-empty string or cell array of mode names.');
        end
        if isempty(input_modes) || any(cellfun(@isempty, input_modes))
            error('HERA:Analysis:InvalidConfig', 'Parameter "selected_modes" must not be empty.');
        end
        for idx = 1:length(input_modes)
            if ~ismember(input_modes{idx}, full_modes)
                error('HERA:Analysis:InvalidConfig', 'Invalid mode "%s" in selected_modes. Must be a combination of "Relaxed", "Default", "Strict".', input_modes{idx});
            end
        end
        selected_modes = input_modes;
    end
    
    selected_methods = {'thr', 'bca', 'rnk'};
    if isfield(customConfig, 'selected_methods')
        valid_methods = {'thr', 'bca', 'rnk'};
        smeth_raw = customConfig.selected_methods;
        if ischar(smeth_raw)
            input_methods = {strtrim(smeth_raw)};
        elseif iscellstr(smeth_raw) || isstring(smeth_raw)
            input_methods = cellstr(smeth_raw(:)');
        else
            error('HERA:Analysis:InvalidConfig', 'Parameter "selected_methods" must be a non-empty string or cell array of method names.');
        end
        if isempty(input_methods) || any(cellfun(@isempty, input_methods))
            error('HERA:Analysis:InvalidConfig', 'Parameter "selected_methods" must not be empty.');
        end
        for idx = 1:length(input_methods)
            if ~ismember(input_methods{idx}, valid_methods)
                error('HERA:Analysis:InvalidConfig', 'Invalid method "%s" in selected_methods. Must be a combination of "thr", "bca", "rnk".', input_methods{idx});
            end
        end
        selected_methods = input_methods;
    end
    
    %% 2. Data Scenarios
    % Define the 8 core scenarios with stable IDs and scaling logic defaults.
    % Base: Starting mean/offset, Step: Gap between means, SD: Noise, rho: Paired subject correlation.
    % Scenario calibration:
    %   - Fixed 'id' decouples RNG seeding from subset position in simulate.m.
    %   - Step = 0.75 / 0.27 / 1.50 (SD = 2.0) target Cliff's delta ~ 0.40 / 0.15 / 0.70.
    %   - Likert sets Step = NaN, End = 5.0 to spread N candidates evenly across [Base, End] on 1-7.
    %   - Bimodal uses Base = 10, Base2 = 15, SD = 1 (5-SD mode separation) with Step = 1.5.
    sc_defs = [
        struct('id', 1, 'name', 'Baseline-S',    'n', 25,  'Dist', 'Normal',       'Base', 10.0, 'Step', 0.75, 'End', NaN,  'Base2', NaN,  'SD', 2.0, 'rho', 0.0, 'nan_rate', 0.0); 
        struct('id', 2, 'name', 'Baseline-M',    'n', 50,  'Dist', 'Normal',       'Base', 10.0, 'Step', 0.75, 'End', NaN,  'Base2', NaN,  'SD', 2.0, 'rho', 0.0, 'nan_rate', 0.0); 
        struct('id', 3, 'name', 'Baseline-L',    'n', 100, 'Dist', 'Normal',       'Base', 10.0, 'Step', 0.75, 'End', NaN,  'Base2', NaN,  'SD', 2.0, 'rho', 0.0, 'nan_rate', 0.0); 
        struct('id', 4, 'name', 'Skewness',      'n', 50,  'Dist', 'Skewed',       'Base', 2.0,  'Step', 0.1,  'End', NaN,  'Base2', NaN,  'SD', 0.4, 'rho', 0.0, 'nan_rate', 0.0);
        struct('id', 5, 'name', 'Quantization',  'n', 50,  'Dist', 'Likert',       'Base', 3.0,  'Step', NaN,  'End', 5.0,  'Base2', NaN,  'SD', 1.5, 'rho', 0.0, 'nan_rate', 0.0);
        struct('id', 6, 'name', 'Bimodality',    'n', 50,  'Dist', 'Bimodal',      'Base', 10.0, 'Step', 1.5,  'End', NaN,  'Base2', 15.0, 'SD', 1.0, 'rho', 0.0, 'nan_rate', 0.0);
        struct('id', 7, 'name', 'Sensitivity',   'n', 50,  'Dist', 'Small Effect', 'Base', 10.0, 'Step', 0.27, 'End', NaN,  'Base2', NaN,  'SD', 2.0, 'rho', 0.0, 'nan_rate', 0.0); 
        struct('id', 8, 'name', 'Discrimination','n', 50,  'Dist', 'Large Effect', 'Base', 10.0, 'Step', 1.50, 'End', NaN,  'Base2', NaN,  'SD', 2.0, 'rho', 0.0, 'nan_rate', 0.0)  
    ];
    
    % Scenario Selection Logic ID
    % Default: Run all defined scenarios
    selected_idx = 1:length(sc_defs);
   
    % Selected Scenarios
    if isfield(customConfig, 'selected_scenarios')
        sel_sc_raw = customConfig.selected_scenarios;
        if ~isnumeric(sel_sc_raw) || isempty(sel_sc_raw) || ~isreal(sel_sc_raw) || ...
                any(~isfinite(sel_sc_raw(:))) || any(mod(sel_sc_raw(:), 1) ~= 0)
            error('HERA:Analysis:InvalidConfig', ...
                'selected_scenarios must be a non-empty vector of finite integer indices between 1 and %d.', length(sc_defs));
        end
        selected_idx = double(sel_sc_raw(:)');
        % Validate bounds and uniqueness
        if any(selected_idx < 1 | selected_idx > length(sc_defs))
            error('HERA:Analysis:InvalidConfig', ...
                'selected_scenarios contains invalid indices. Must be between 1 and %d.', length(sc_defs));
        end
        if numel(unique(selected_idx)) ~= numel(selected_idx)
            error('HERA:Analysis:InvalidConfig', ...
                'selected_scenarios must not contain duplicate indices.');
        end
    elseif isfield(customConfig, 'num_scenarios')
        ns_raw = customConfig.num_scenarios;
        if ~isnumeric(ns_raw) || ~isscalar(ns_raw) || ~isreal(ns_raw) || ~isfinite(ns_raw) || mod(ns_raw, 1) ~= 0
            error('HERA:Analysis:InvalidConfig', ...
                'num_scenarios must be an integer scalar between 1 and %d.', length(sc_defs));
        end
        num_target = double(ns_raw);
        if num_target >= 1 && num_target <= length(sc_defs)
            selected_idx = 1:num_target;
        else
            error('HERA:Analysis:InvalidConfig', ...
                'num_scenarios must be between 1 and %d. Provided: %d.', length(sc_defs), num_target);
        end
    end

    % Parse JSON Overrides for Scenarios (supports struct arrays and heterogeneous cell arrays from jsondecode)
    if isfield(customConfig, 'scenarios') && ~isempty(customConfig.scenarios)
        ov_raw = customConfig.scenarios;
        if isstruct(ov_raw)
            ov_list = num2cell(ov_raw(:)');
        elseif iscell(ov_raw)
            ov_list = ov_raw(:)';
            if ~all(cellfun(@(x) isstruct(x) && isscalar(x), ov_list))
                error('HERA:Analysis:InvalidConfig', 'Each entry in "scenarios" must be a scalar struct/object.');
            end
        else
            error('HERA:Analysis:InvalidConfig', '"scenarios" must be a struct array or cell array of structs.');
        end

        % Align overrides by explicit 'id' when all entries provide one, else 1-to-1 with selected_idx or sc_defs.
        all_have_id = all(cellfun(@(x) isfield(x, 'id') && isnumeric(x.id) && isscalar(x.id) ...
            && isreal(x.id) && isfinite(x.id) && mod(x.id, 1) == 0, ov_list));
        if all_have_id
            override_targets = cellfun(@(x) double(x.id), ov_list);
            if any(override_targets < 1 | override_targets > length(sc_defs)) || numel(unique(override_targets)) ~= numel(override_targets)
                error('HERA:Analysis:InvalidConfig', 'Scenario override "id" values must be unique integers between 1 and %d.', length(sc_defs));
            end
        elseif numel(ov_list) == numel(selected_idx)
            override_targets = selected_idx;
        elseif numel(ov_list) == length(sc_defs)
            override_targets = 1:length(sc_defs);
        else
            error('HERA:Analysis:InvalidConfig', ...
                'Scenario override count (%d) does not match selected_scenarios (%d) or default scenarios (%d); include explicit "id" fields to map subsets.', ...
                numel(ov_list), numel(selected_idx), length(sc_defs));
        end

        for k = 1:length(override_targets)
            i = override_targets(k);
            ov = ov_list{k};
            % Loop through fields to allow partial overrides
            f_ov = fieldnames(ov);
            for f = 1:length(f_ov)
                fname = f_ov{f};
                if isfield(sc_defs(i), fname) && ~strcmp(fname, 'id')
                    val = ov.(fname);
                    if strcmp(fname, 'name')
                        if ~isempty(val) && ~(ischar(val) || (isstring(val) && isscalar(val)))
                            error('HERA:Analysis:InvalidConfig', 'Scenario %d: "name" must be a string or empty.', i);
                        end
                        sc_defs(i).name = char(val);
                    elseif strcmp(fname, 'n')
                        if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val) || mod(val, 1) ~= 0
                            error('HERA:Analysis:InvalidConfig', 'Scenario %d: "n" must be a finite real integer scalar.', i);
                        end
                        sc_defs(i).n = double(val);
                    elseif strcmp(fname, 'Dist')
                        if ~(ischar(val) || (isstring(val) && isscalar(val))) || strlength(strtrim(string(val))) == 0
                            error('HERA:Analysis:InvalidConfig', 'Scenario %d: "Dist" must be a non-empty string.', i);
                        end
                        sc_defs(i).Dist = char(strtrim(string(val)));
                    elseif ismember(fname, {'Base','Step','End','Base2','SD','rho','nan_rate'})
                        if isempty(val)
                            if ismember(fname, {'Base','Step','End','Base2','SD'})
                                % Preserve NaN for JSON null values (decoded as empty numeric [])
                                sc_defs(i).(fname) = NaN;
                            else
                                sc_defs(i).(fname) = 0.0;
                            end
                        else
                            if ~isnumeric(val) || ~isscalar(val) || ~isreal(val)
                                error('HERA:Analysis:InvalidConfig', 'Scenario %d: "%s" must be a real numeric scalar.', i, fname);
                            end
                            sc_defs(i).(fname) = double(val);
                        end
                    end
                end
            end
        end
    end
    
    % Apply Selection
    sc_defs = sc_defs(selected_idx);

    % Preserve original field order ('name' before 'id') so configuration_*.json key order stays identical.
    n_scen = length(sc_defs);
    scenarios = repmat(struct('name', '', 'id', 0, 'n', 0, 'Dist', '', 'Base', NaN, ...
        'Step', NaN, 'End', NaN, 'Base2', NaN, 'SD', NaN, 'rho', 0.0, 'nan_rate', 0.0, 'DataSummary', ''), 1, n_scen);
    for i = 1:n_scen
        def = sc_defs(i);
        
        % Robustness Check for n (Sample size)
        if def.n < 20
            fprintf('Warning (Scenario %d): n = %d is quite small for bootstrap-based accuracy studies.\n', i, def.n);
        end
        if def.n < 5
            % Clamp to n = 5 so bootstrap, jackknife BCa, and paired Wilcoxon tests remain non-degenerate in batch studies.
            fprintf('Error (Scenario %d): n must be at least 5. Setting n = 5.\n', i);
            def.n = 5;
        end

        % Generate Dynamic Name if not overridden (simple n = [val])
        if isempty(def.name)
            scenarios(i).name = sprintf('n = %d', def.n);
        else
            scenarios(i).name = def.name;
        end
        
        scenarios(i).id = def.id;
        scenarios(i).n = def.n;
        scenarios(i).Dist = def.Dist;
        
        % Store scaling parameters and metadata for simulate.m/reports
        scenarios(i).Base     = def.Base;
        scenarios(i).Step     = def.Step;
        scenarios(i).End      = def.End;
        scenarios(i).Base2    = def.Base2;
        scenarios(i).SD       = def.SD;
        scenarios(i).rho      = def.rho;
        scenarios(i).nan_rate = def.nan_rate;
        
        % Validate distribution parameters and generate dynamic DataSummary
        if ~isfinite(def.rho) || def.rho < 0 || def.rho >= 1
            error('HERA:Analysis:InvalidConfig', 'Scenario %d: "rho" must be finite in [0, 1).', i);
        end
        if ~isfinite(def.nan_rate) || def.nan_rate < 0 || def.nan_rate >= 1
            error('HERA:Analysis:InvalidConfig', 'Scenario %d: "nan_rate" must be finite in [0, 1).', i);
        end
        switch def.Dist
            case {'Normal', 'Large Effect', 'Small Effect'}
                if ~isfinite(def.Base) || ~isfinite(def.Step) || ~isfinite(def.SD) || def.SD <= 0
                    error('HERA:Analysis:InvalidConfig', 'Scenario %d (%s): finite Base, Step, and SD > 0 are required.', i, def.Dist);
                end
                scenarios(i).DataSummary = sprintf('%d Datasets, Means %.1f-%.1f, SD = %.1f', ...
                    N, def.Base, def.Base + (N-1)*def.Step, def.SD);
            case 'Null'
                if ~isfinite(def.Base) || ~isfinite(def.SD) || def.SD <= 0
                    error('HERA:Analysis:InvalidConfig', 'Scenario %d (Null): finite Base and SD > 0 are required.', i);
                end
                scenarios(i).DataSummary = sprintf('%d Datasets, Identical Means %.1f, SD = %.1f (Null)', ...
                    N, def.Base, def.SD);
            case 'Skewed'
                if ~isfinite(def.Base) || ~isfinite(def.Step) || ~isfinite(def.SD) || def.SD <= 0
                    error('HERA:Analysis:InvalidConfig', 'Scenario %d (Skewed): finite Base, Step, and SD > 0 are required.', i);
                end
                scenarios(i).DataSummary = sprintf('%d Datasets, Means %.1f-%.1f (Log), SD = %.1f (Log)', ...
                    N, def.Base, def.Base + (N-1)*def.Step, def.SD);
            case 'Likert'
                if ~isfinite(def.Base) || ~isfinite(def.End) || ~isfinite(def.SD) || def.SD <= 0
                    error('HERA:Analysis:InvalidConfig', 'Scenario %d (Likert): finite Base, End, and SD > 0 are required.', i);
                end
                scenarios(i).DataSummary = sprintf('%d Datasets, Scale 1-7, Means %.1f-%.1f, SD = %.1f', ...
                    N, def.Base, def.End, def.SD);
            case 'Bimodal'
                if ~isfinite(def.Base) || ~isfinite(def.Base2) || ~isfinite(def.Step) || ~isfinite(def.SD) || def.SD <= 0
                    error('HERA:Analysis:InvalidConfig', 'Scenario %d (Bimodal): finite Base, Base2, Step, and SD > 0 are required.', i);
                end
                % For Bimodal, we show both means and the internal SD
                scenarios(i).DataSummary = sprintf('%d Datasets, Mix Means %.1f & %.1f, Mode SD = %.1f', ...
                    N, def.Base, def.Base2, def.SD);
            otherwise
                error('HERA:Analysis:InvalidConfig', 'Scenario %d: unsupported Dist "%s".', i, def.Dist);
        end
    end
    
    %% 3. Parameter Sets
    % Field legend: n = trials, sm = smoothing window, st = stability streak, tol = convergence tolerance, start/step/end = B grid.
    % Relaxed/Default/Strict vary only (n, sm, st) while holding tol and B grid fixed to isolate stringency;
    % BCa uses wider tol (0.03) and higher B_end (20000) vs discrete Ranking (tol 0.005, B_end 2500).
    % Thresholds (aligned with HERA.default().bootstrap_thresholds.B_end = 15000)
    p_thr{1} = struct('n', 15, 'sm', 2, 'st', 2, 'tol', 0.01, 'start', 100, 'step', 100, 'end', 15000); 
    p_thr{2} = struct('n', 25, 'sm', 3, 'st', 3, 'tol', 0.01, 'start', 100, 'step', 100, 'end', 15000); 
    p_thr{3} = struct('n', 35, 'sm', 4, 'st', 4, 'tol', 0.01, 'start', 100, 'step', 100, 'end', 15000); 
    
    % BCa Confidence Intervals
    p_bca{1} = struct('n', 20, 'sm', 2, 'st', 2, 'tol', 0.03, 'start', 100, 'step', 200, 'end', 20000); 
    p_bca{2} = struct('n', 30, 'sm', 3, 'st', 3, 'tol', 0.03, 'start', 100, 'step', 200, 'end', 20000);
    p_bca{3} = struct('n', 40, 'sm', 4, 'st', 4, 'tol', 0.03, 'start', 100, 'step', 200, 'end', 20000); 
    
    % Ranking Stability
    p_rank{1} = struct('n', 10, 'sm', 2, 'st', 2, 'tol', 0.005, 'start', 50, 'step', 25, 'end', 2500); 
    p_rank{2} = struct('n', 15, 'sm', 3, 'st', 3, 'tol', 0.005, 'start', 50, 'step', 25, 'end', 2500);
    p_rank{3} = struct('n', 20, 'sm', 4, 'st', 4, 'tol', 0.005, 'start', 50, 'step', 25, 'end', 2500); 
    
    params = struct();
    if ismember('thr', selected_methods), params.thr = p_thr; end
    if ismember('bca', selected_methods), params.bca = p_bca; end
    if ismember('rnk', selected_methods), params.rnk = p_rank; end

    % Reference settings (High B values for "Truth")
    % Set 2x-4x above each method's B_end to yield low-variance asymptotic reference estimates.
    ref_B_thr = 30000; ref_B_bca = 50000; ref_B_rnk = 10000;
    
    % Override and validate Reference settings
    if isfield(customConfig, 'refs') && isstruct(customConfig.refs)
        if isfield(customConfig.refs, 'thr'), ref_B_thr = customConfig.refs.thr; end
        if isfield(customConfig.refs, 'bca'), ref_B_bca = customConfig.refs.bca; end
        if isfield(customConfig.refs, 'rnk'), ref_B_rnk = customConfig.refs.rnk; end
    end
    refs.thr = validate_ref_spec(ref_B_thr, 'refs.thr');
    refs.bca = validate_ref_spec(ref_B_bca, 'refs.bca');
    refs.rnk = validate_ref_spec(ref_B_rnk, 'refs.rnk');
    
    %% 4. Base Framework Config
    % Validate single-metric convergence ('M1') with reports/CSVs/console disabled to prevent worker I/O contention.
    cfg_base = HERA.default();
    cfg_base.create_reports = false;
    cfg_base.metric_names = {'SimMetric'};
    cfg_base.ranking_mode = 'M1';
    cfg_base.timestamp = 'RobustnessStudy';
    cfg_base.quiet_mode = true;
    cfg_base.create_csvs = false;
    % Dynamic Target Memory Calculation (delegated to shared HERA.run.get_target_memory)
    ram_gb = NaN;
    try
        [target_mem, ram_gb, ~] = HERA.run.get_target_memory(cfg_base);
        if isnan(ram_gb)
            fprintf('Warning: RAM detection failed. Using fallback: %d MB.\n', target_mem);
        else
            fprintf('System RAM: %.1f GB. Dynamic target_memory: %d MB.\n', ram_gb, target_mem);
        end
    catch
        target_mem = 200;
        fprintf('Error in RAM detection. Using fallback: %d MB.\n', target_mem);
    end
    % Support customConfig.system.target_memory or top-level target_memory (fallback)
    val_mem = [];
    mem_src = '';
    if isfield(customConfig, 'system') && isstruct(customConfig.system) ...
            && isfield(customConfig.system, 'target_memory') && ~isempty(customConfig.system.target_memory)
        val_mem = customConfig.system.target_memory;
        mem_src = ' (system)';
    elseif isfield(customConfig, 'target_memory') && ~isempty(customConfig.target_memory)
        val_mem = customConfig.target_memory;
    end
    if ~isempty(val_mem)
        is_auto_mem = (ischar(val_mem) && strcmpi(strtrim(val_mem), 'auto')) || ...
                      (isstring(val_mem) && isscalar(val_mem) && strcmpi(strtrim(val_mem), "auto"));
        if ~is_auto_mem
            if ~isnumeric(val_mem) || ~isscalar(val_mem) || ~isreal(val_mem) || ~isfinite(val_mem) || val_mem <= 0
                if ~isempty(mem_src)
                    error('HERA:Analysis:InvalidConfig', 'system.target_memory must be numeric.');
                end
                error('HERA:Analysis:InvalidConfig', 'target_memory must be numeric.');
            end
            target_mem = val_mem;
            fprintf('Overriding memory via Config%s: %d MB.\n', mem_src, target_mem);
        end
    end
    cfg_base.system.target_memory = target_mem;

    % Support customConfig.system.num_workers or top-level num_workers (fallback)
    if isfield(customConfig, 'system') && isstruct(customConfig.system) ...
        && isfield(customConfig.system, 'num_workers') && ~isempty(customConfig.system.num_workers)
        cfg_base.num_workers = customConfig.system.num_workers;
    elseif isfield(customConfig, 'num_workers') && ~isempty(customConfig.num_workers)
        cfg_base.num_workers = customConfig.num_workers;
    else
        cfg_base.num_workers = 'auto'; % Default
    end
    
    % Final Validation for num_workers (preserve fallback to 'auto' on invalid values)
    is_auto = (ischar(cfg_base.num_workers) && strcmpi(strtrim(cfg_base.num_workers), 'auto')) || ...
              (isstring(cfg_base.num_workers) && isscalar(cfg_base.num_workers) && strcmpi(strtrim(cfg_base.num_workers), "auto"));
    is_valid_num_workers = isnumeric(cfg_base.num_workers) && isscalar(cfg_base.num_workers) && ...
        isreal(cfg_base.num_workers) && isfinite(cfg_base.num_workers) && ...
        cfg_base.num_workers >= 1 && mod(cfg_base.num_workers, 1) == 0;
    if is_auto
        cfg_base.num_workers = 'auto';
    elseif ~is_valid_num_workers
        fprintf('Warning: Invalid num_workers provided. Falling back to "auto".\n');
        cfg_base.num_workers = 'auto';
    else
        cfg_base.num_workers = double(cfg_base.num_workers);
    end

    cfg_base.system.selected_methods = selected_methods;
    
    cfg_base.simulation_seed = 123;
    if isfield(customConfig, 'simulation_seed')
        cfg_base.simulation_seed = validate_seed_uint32(customConfig.simulation_seed, 'simulation_seed');
    end
    
    if isfield(customConfig, 'bootstrap_seed_offset')
        cfg_base.bootstrap_seed_offset = validate_seed_uint32(customConfig.bootstrap_seed_offset, 'bootstrap_seed_offset');
    end
    
    % Scale reference_step_offset with n_sims_per_cond so Thr/BCa/Rnk reference streams never overlap at n_sims >= 1001.
    cfg_base.reference_step_offset = max(1000, round(n_sims_per_cond) + 1);
    if isfield(customConfig, 'reference_step_offset')
        cfg_base.reference_step_offset = validate_seed_uint32(customConfig.reference_step_offset, 'reference_step_offset');
    end
    
    cfg_base.reference_seed_offset = max(5000, round(n_sims_per_cond) + 1);
    if isfield(customConfig, 'reference_seed_offset')
        cfg_base.reference_seed_offset = validate_seed_uint32(customConfig.reference_seed_offset, 'reference_seed_offset');
    end
    
    % Scale scenario seed offset dynamically for large simulation counts to avoid collisions:
    % max seed in scenario k is base + (k-1)*scenario_offset + n_sims + ref_offset + 3*ref_step_offset,
    % so scenario_offset >= n_sims + ref_offset + 4*ref_step_offset prevents cross-scenario overlaps for all n_sims.
    cfg_base.scenario_seed_offset = max([10000, round(n_sims_per_cond) * 3, ...
        round(n_sims_per_cond) + cfg_base.reference_seed_offset + 4 * cfg_base.reference_step_offset]);
    if isfield(customConfig, 'scenario_seed_offset')
        cfg_base.scenario_seed_offset = validate_seed_uint32(customConfig.scenario_seed_offset, 'scenario_seed_offset');
    end
    
    % Override Params using customConfig
    if isfield(customConfig, 'modes') && isstruct(customConfig.modes)
        fields = {'Relaxed', 'Default', 'Strict'};
        for i=1:length(fields)
            f = fields{i};
            if isfield(customConfig.modes, f) && isstruct(customConfig.modes.(f))
                cu = customConfig.modes.(f);
                
                % Parse 'thr', 'bca', 'rnk' sub-structs if provided
                sub_methods = {'thr', 'bca', 'rnk'};
                for s_idx = 1:length(sub_methods)
                    sm = sub_methods{s_idx};
                    if isfield(cu, sm) && isstruct(cu.(sm))
                        sub_data = cu.(sm);
                        fn = fieldnames(sub_data);
                        for f_idx = 1:length(fn)
                            fname = fn{f_idx};
                            % We only override if it's a known numeric parameter (allow empty [] for sm/st)
                            if ismember(fname, {'n', 'sm', 'st', 'tol', 'start', 'step', 'end'})
                                fval = sub_data.(fname);
                                is_empty_opt = isempty(fval) && ismember(fname, {'sm', 'st'});
                                if ~is_empty_opt && (~isnumeric(fval) || ~isscalar(fval) || ~isreal(fval))
                                    error('HERA:Analysis:InvalidConfig', 'Mode %s/%s: Field "%s" must be a real numeric scalar.', f, sm, fname);
                                end
                                switch sm
                                    case 'thr', p_thr{i}.(fname) = fval;
                                    case 'bca', p_bca{i}.(fname) = fval;
                                    case 'rnk', p_rank{i}.(fname) = fval;
                                end
                            end
                        end
                    end
                end
            end
        end
        % Re-assign to params based on selected_methods
        if ismember('thr', selected_methods), params.thr = p_thr; end
        if ismember('bca', selected_methods), params.bca = p_bca; end
        if ismember('rnk', selected_methods), params.rnk = p_rank; end
    end
    
    % Validate parameter ranges (after all overrides applied)
    validate_convergence_params(p_thr, 'Thresholds');
    validate_convergence_params(p_bca, 'BCa');
    validate_convergence_params(p_rank, 'Ranking');
    
    % Subset modes and parameters according to selected_modes
    % Indexing full_modes preserves canonical severity order (Relaxed -> Default -> Strict) and fixed Red/Blue/Green colors.
    mode_indices = find(ismember(full_modes, selected_modes));
    modes = full_modes(mode_indices); % Ensure correct output format and order
    
    if ismember('thr', selected_methods), p_thr = p_thr(mode_indices); end
    if ismember('bca', selected_methods), p_bca = p_bca(mode_indices); end
    if ismember('rnk', selected_methods), p_rank = p_rank(mode_indices); end
    
    % Update params struct with subset arrays
    if ismember('thr', selected_methods), params.thr = p_thr; end
    if ismember('bca', selected_methods), params.bca = p_bca; end
    if ismember('rnk', selected_methods), params.rnk = p_rank; end
    
    % Upper limits for visualization (max across all modes, re-evaluating in case it changed)
    limits = struct();
    if ismember('thr', selected_methods), limits.thr = max(cellfun(@(x) x.end, p_thr)); else, limits.thr = NaN; end
    if ismember('bca', selected_methods), limits.bca = max(cellfun(@(x) x.end, p_bca)); else, limits.bca = NaN; end
    if ismember('rnk', selected_methods), limits.rnk = max(cellfun(@(x) x.end, p_rank)); else, limits.rnk = NaN; end
    
    % Okabe-Ito CVD-safe palette for Relaxed (vermilion), Default (blue), and Strict (bluish green)
    full_colors = [0.85, 0.37, 0.01; 0.00, 0.45, 0.70; 0.00, 0.62, 0.45]; 
    colors = full_colors(mode_indices, :);
end

function ref_out = validate_ref_spec(ref_val, label)
% VALIDATE_REF_SPEC - Validates a reference bootstrap specification (scalar B or convergence struct).
%
% Inputs:
%   ref_val - Positive finite integer scalar B or scalar struct with n, sm, st, tol, start, step, end.
%   label   - (char) Config key label for contextual error messages.
%
% Outputs:
%   ref_out - Validated scalar double or convergence parameter struct.
    if isstruct(ref_val) && isscalar(ref_val)
        req_fields = {'n', 'sm', 'st', 'tol', 'start', 'step', 'end'};
        if ~all(isfield(ref_val, req_fields))
            error('HERA:Analysis:InvalidConfig', '%s struct must contain fields: %s.', label, strjoin(req_fields, ', '));
        end
        validate_convergence_params({ref_val}, label);
        ref_out = ref_val;
    elseif isnumeric(ref_val) && isscalar(ref_val) && isreal(ref_val) && isfinite(ref_val) ...
            && ref_val >= 1 && mod(ref_val, 1) == 0
        ref_out = double(ref_val);
    else
        error('HERA:Analysis:InvalidConfig', '%s must be a positive finite integer or a valid convergence struct.', label);
    end
end

function seed_val = validate_seed_uint32(raw_val, label)
% VALIDATE_SEED_UINT32 - Validates a scalar RNG seed or offset in [0, 2^32 - 1].
%
% Inputs:
%   raw_val - Candidate numeric seed/offset value.
%   label   - (char) Config key label for contextual error messages.
%
% Outputs:
%   seed_val - Validated double integer in [0, 2^32 - 1].
    if ~isnumeric(raw_val) || ~isscalar(raw_val) || ~isreal(raw_val) || ~isfinite(raw_val) ...
            || mod(raw_val, 1) ~= 0 || raw_val < 0 || raw_val >= 2^32
        error('HERA:Analysis:InvalidConfig', 'Parameter "%s" must be an integer in [0, 2^32 - 1].', label);
    end
    seed_val = double(raw_val);
end

function validate_convergence_params(p_cells, method_label)
% VALIDATE_CONVERGENCE_PARAMS - Validates bootstrap convergence parameter ranges.
%
% Inputs:
%   p_cells      - {1 x K} cell array of mode parameter structs (start, step, end, tol, n, sm, st).
%   method_label - (char) Method name label for contextual error messages.
% Enforces start >= 1, start < end, step > 0, tol > 0, n >= 1, and integer/empty sm, st.
    mode_names = {'Relaxed', 'Default', 'Strict'};
    for i = 1:length(p_cells)
        p = p_cells{i};
        if isscalar(p_cells)
            label = method_label;
        else
            label = sprintf('%s/%s', method_label, mode_names{i});
        end
        for fname_cell = {'start', 'step', 'end', 'n'}
            fn = fname_cell{1};
            v = p.(fn);
            if ~isnumeric(v) || ~isscalar(v) || ~isreal(v) || ~isfinite(v) || mod(v, 1) ~= 0
                error('HERA:Analysis:InvalidConfig', '%s: %s must be a finite real integer scalar.', label, fn);
            end
        end
        if ~isnumeric(p.tol) || ~isscalar(p.tol) || ~isreal(p.tol) || ~isfinite(p.tol) || p.tol <= 0
            error('HERA:Analysis:InvalidConfig', '%s: tol must be a finite real value > 0.', label);
        end
        if p.start < 1
            error('HERA:Analysis:InvalidConfig', '%s: start (%d) must be >= 1.', label, p.start);
        end
        if p.start >= p.end
            error('HERA:Analysis:InvalidConfig', '%s: start (%d) must be < end (%d).', label, p.start, p.end);
        end
        if p.step <= 0
            error('HERA:Analysis:InvalidConfig', '%s: step must be > 0.', label);
        end
        if p.n < 1
            error('HERA:Analysis:InvalidConfig', '%s: n (convergence trials) must be >= 1.', label);
        end
        for fname_cell = {'sm', 'st'}
            fn = fname_cell{1};
            v = p.(fn);
            if ~isempty(v) && (~isnumeric(v) || ~isscalar(v) || ~isreal(v) || ~isfinite(v) || mod(v, 1) ~= 0 || v < 1)
                error('HERA:Analysis:InvalidConfig', '%s: %s must be empty or a positive finite integer.', label, fn);
            end
        end
    end
end
