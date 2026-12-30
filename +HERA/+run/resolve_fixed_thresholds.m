function spec = resolve_fixed_thresholds(config, num_metrics, lang)
% RESOLVE_FIXED_THRESHOLDS - Normalizes and validates optional user-defined fixed thresholds.
%
% Syntax:
%   spec = HERA.run.resolve_fixed_thresholds(config, num_metrics)
%   spec = HERA.run.resolve_fixed_thresholds(config, num_metrics, lang)
%
% Description:
%   Centralizes parsing, broadcasting, and fail-fast validation for optional fixed
%   effect-size thresholds (`fixed_d_thresh`, `fixed_rel_thresh`) and the optional
%   SEM lower-bound guard (`fixed_rel_sem_cap`).
%
%   Supported formats for `fixed_d_thresh` and `fixed_rel_thresh`:
%   - Empty (`[]`, `""`, or omitted): All metrics use dynamic bootstrap thresholds.
%   - Numeric scalar: Broadcast to all `num_metrics` metrics (`NaN` = dynamic).
%   - Numeric vector of length `num_metrics`: Per-metric values (`NaN` = dynamic).
%   - Cell array of length `num_metrics` (e.g., from `jsondecode('[0.2, null, 0.15]')`
%     or Python `[0.2, None, 0.15]`): Empty/`NaN`/`"auto"` cells map to `NaN` (dynamic).
%
%   Domain validation (fail-fast):
%   - `fixed_d_thresh`: Finite values must lie in [0, 1] (|Cliff's Delta| range).
%   - `fixed_rel_thresh`: Finite values must be >= 0 (ratio-scale relative difference).
%   - `fixed_rel_sem_cap`: Scalar logical (or numeric 0/1); defaults to `false`.
%
% Workflow:
%   1. Extract raw fixed-threshold fields and SEM lower-bound toggle from config.
%   2. Parse, broadcast, and domain-validate fixed_d_thresh ([0, 1]) and fixed_rel_thresh ([0, Inf)).
%   3. Strictly validate fixed_rel_sem_cap and return derived is_fixed/any/all flags.
%
% Inputs:
%   config      - (struct) Configuration struct optionally containing fixed threshold fields.
%   num_metrics - (double) Number of active metrics (1, 2, or 3).
%   lang        - (struct, optional) Language pack for localized error messages.
%
% Outputs:
%   spec - (struct) Normalized threshold specification:
%          .fixed_d           - [1 x M] double (finite value in [0, 1] or NaN for dynamic).
%          .fixed_rel         - [1 x M] double (finite value >= 0 or NaN for dynamic).
%          .is_fixed_d        - [1 x M] logical mask (true where Cliff's Delta is fixed).
%          .is_fixed_rel      - [1 x M] logical mask (true where RelDiff is fixed).
%          .fixed_rel_sem_cap - (1,1) logical flag (true enforces max(fixed_rel, min_rel_thresh)).
%          .any_fixed         - (1,1) logical (true if at least one metric/effect is fixed).
%          .any_dynamic       - (1,1) logical (true if at least one metric/effect is dynamic).
%          .all_fixed         - (1,1) logical (true if every metric/effect is fixed).
%
% Author: Lukas von Erdmannsdorff

    arguments
        config (1,1) struct
        num_metrics (1,1) double {mustBeFinite, mustBePositive, mustBeInteger}
        lang = struct()
    end

    % 1. Extract raw fields with safe backward-compatible defaults
    raw_d = [];
    if isfield(config, 'fixed_d_thresh')
        raw_d = config.fixed_d_thresh;
    end
    raw_rel = [];
    if isfield(config, 'fixed_rel_thresh')
        raw_rel = config.fixed_rel_thresh;
    end
    raw_sem_cap = false;
    if isfield(config, 'fixed_rel_sem_cap') && ~isempty(config.fixed_rel_sem_cap)
        raw_sem_cap = config.fixed_rel_sem_cap;
    end

    % 2. Parse and validate fixed Cliff's Delta thresholds in [0, 1]
    fixed_d = parse_threshold_vector(raw_d, num_metrics, 0, 1, 'fixed_d_thresh', lang);

    % 3. Parse and validate fixed Relative Difference thresholds in [0, Inf)
    fixed_rel = parse_threshold_vector(raw_rel, num_metrics, 0, Inf, 'fixed_rel_thresh', lang);

    % 4. Validate SEM lower-bound toggle
    % Strict check avoids MATLAB's logical('false') == true and arbitrary non-zero coercion pitfalls.
    if islogical(raw_sem_cap) && isscalar(raw_sem_cap)
        fixed_rel_sem_cap = raw_sem_cap;
    elseif isnumeric(raw_sem_cap) && isscalar(raw_sem_cap) && isreal(raw_sem_cap) && isfinite(raw_sem_cap) && (raw_sem_cap == 0 || raw_sem_cap == 1)
        fixed_rel_sem_cap = logical(raw_sem_cap);
    else
        error('HERA:InvalidThreshold', '%s', get_err_msg(lang, 'invalid_fixed_sem_cap', ...
            'Invalid "fixed_rel_sem_cap" value: expected logical true/false.'));
    end

    % 5. Bundle derived flags for clean downstream branching
    is_fixed_d = ~isnan(fixed_d);
    is_fixed_rel = ~isnan(fixed_rel);
    any_fixed = any(is_fixed_d) || any(is_fixed_rel);
    any_dynamic = any(~is_fixed_d) || any(~is_fixed_rel);

    spec = struct();
    spec.fixed_d = fixed_d;
    spec.fixed_rel = fixed_rel;
    spec.is_fixed_d = is_fixed_d;
    spec.is_fixed_rel = is_fixed_rel;
    spec.fixed_rel_sem_cap = fixed_rel_sem_cap;
    spec.any_fixed = any_fixed;
    spec.any_dynamic = any_dynamic;
    spec.all_fixed = ~any_dynamic;
end

function vec = parse_threshold_vector(raw_val, num_metrics, min_bound, max_bound, field_name, lang)
% PARSE_THRESHOLD_VECTOR - Converts scalar, numeric vector, or JSON/Python cell array into [1 x M] double.
%
% Inputs:
%   raw_val     - Empty, scalar, numeric vector, string/char, or cell array from config/JSON/Python.
%   num_metrics - (double) Active metric count M.
%   min_bound   - (double) Inclusive lower domain bound.
%   max_bound   - (double) Inclusive upper domain bound (Inf for unbounded).
%   field_name  - (char) Field name used in localized error messages.
%   lang        - (struct) Localized language pack.
%
% Outputs:
%   vec         - [1 x M] double vector (NaN entries represent dynamic bootstrap metrics).
    % Empty or blank sentinel -> all metrics dynamic
    if isempty(raw_val)
        vec = NaN(1, num_metrics);
        return;
    end

    % Route non-scalar string arrays with cell arrays because jsondecode yields cells for mixed
    % [0.2, null] vs string arrays for ["0.2", "auto"]; scalar strings fall through to broadcast below.
    if iscell(raw_val) || (isstring(raw_val) && ~isscalar(raw_val) && isvector(raw_val))
        % Handles mixed JSON arrays such as [0.2, null, 0.15] and string vectors (incl. missing) uniformly.
        % num2cell preserves scalar string elements including <missing>, whereas cellstr throws on missing.
        if isstring(raw_val)
            entries = num2cell(raw_val(:)');
        else
            entries = raw_val;
        end
        n_elem = numel(entries);
        validate_threshold_length(n_elem, num_metrics, field_name, lang);
        parsed = NaN(1, n_elem);
        for k = 1:n_elem
            parsed(k) = parse_single_entry(entries{k}, field_name, lang);
        end
    elseif isnumeric(raw_val)
        if ~isvector(raw_val) || ~isreal(raw_val)
            error('HERA:InvalidThreshold', get_err_msg(lang, 'invalid_fixed_threshold_type', ...
                'Invalid "%s": expected a numeric scalar, vector, or cell array.'), field_name);
        end
        n_elem = numel(raw_val);
        validate_threshold_length(n_elem, num_metrics, field_name, lang);
        parsed = reshape(double(raw_val), 1, n_elem);
    elseif ischar(raw_val) || (isstring(raw_val) && isscalar(raw_val))
        parsed = parse_single_entry(raw_val, field_name, lang);
    else
        error('HERA:InvalidThreshold', get_err_msg(lang, 'invalid_fixed_threshold_type', ...
            'Invalid "%s": expected a numeric scalar, vector, or cell array.'), field_name);
    end

    % Broadcast scalar to all metrics
    if isscalar(parsed)
        vec = repmat(parsed, 1, num_metrics);
    else
        vec = parsed;
    end

    % Domain validation on all non-NaN (fixed) entries
    for k = 1:num_metrics
        v = vec(k);
        if isnan(v)
            continue;
        end
        if ~isfinite(v) || v < min_bound || v > max_bound
            if isfinite(max_bound)
                error('HERA:InvalidThreshold', get_err_msg(lang, 'invalid_fixed_threshold_range', ...
                    'Invalid "%s" value %.6g at metric %d: must be a finite number in [%g, %g] (or NaN/empty for dynamic).'), ...
                    field_name, v, k, min_bound, max_bound);
            else
                error('HERA:InvalidThreshold', get_err_msg(lang, 'invalid_fixed_threshold_nonneg', ...
                    'Invalid "%s" value %.6g at metric %d: must be a finite number >= %g (or NaN/empty for dynamic).'), ...
                    field_name, v, k, min_bound);
            end
        end
    end
end

function validate_threshold_length(n_elem, num_metrics, field_name, lang)
% VALIDATE_THRESHOLD_LENGTH - Ensures threshold vector length is scalar or matches num_metrics.
%
% Inputs:
%   n_elem      - (double) Element count supplied for the threshold parameter.
%   num_metrics - (double) Expected metric count.
%   field_name  - (char) Parameter name for localized error reporting.
%   lang        - (struct) Localized language pack.
    if n_elem ~= 1 && n_elem ~= num_metrics
        error('HERA:InvalidThreshold', get_err_msg(lang, 'invalid_fixed_threshold_length', ...
            'Invalid "%s": expected empty, scalar, or %d element(s) matching metric_names, got %d.'), ...
            field_name, num_metrics, n_elem);
    end
end

function v = parse_single_entry(entry, field_name, lang)
% PARSE_SINGLE_ENTRY - Converts one cell/string/scalar element to double (NaN for dynamic sentinels).
%
% Inputs:
%   entry      - Single cell, numeric scalar, or char/string token.
%   field_name - (char) Parameter name for localized error messages.
%   lang       - (struct) Localized language pack.
%
% Outputs:
%   v          - (double) Parsed real threshold scalar or NaN for dynamic sentinels.
    if isempty(entry)
        v = NaN;
        return;
    end
    if isnumeric(entry) && isscalar(entry) && isreal(entry)
        v = double(entry);
        return;
    end
    if ischar(entry) || (isstring(entry) && isscalar(entry))
        if isstring(entry) && ismissing(entry)
            v = NaN;
            return;
        end
        tok = strtrim(char(entry));
        % Unify MATLAB CLI ('auto'), JSON ('null'), and Python/numeric ('nan') dynamic sentinels into NaN.
        if isempty(tok) || strcmpi(tok, 'auto') || strcmpi(tok, 'nan') || strcmpi(tok, 'null')
            v = NaN;
            return;
        end
        num_val = str2double(tok);
        % Require isreal because MATLAB's str2double parses strings like '1+2i' into finite non-NaN complex doubles.
        if ~isnan(num_val) && isreal(num_val)
            v = num_val;
            return;
        end
    end
    error('HERA:InvalidThreshold', get_err_msg(lang, 'invalid_fixed_threshold_type', ...
        'Invalid "%s": expected a numeric scalar, vector, or cell array.'), field_name);
end

function msg = get_err_msg(lang, key, fallback)
% GET_ERR_MSG - Returns localized error format string from lang.errors if available.
%
% Inputs:
%   lang     - (struct) Localized language pack (may be empty or partial).
%   key      - (char) Field name to look up under lang.errors.
%   fallback - (char) Default English format string if key is absent.
%
% Outputs:
%   msg      - (char) Resolved format string.
    if isstruct(lang) && isfield(lang, 'errors') && isstruct(lang.errors) && isfield(lang.errors, key)
        msg = lang.errors.(key);
    else
        msg = fallback;
    end
end
