function [metric_names, metric_fields] = detect_active_metrics(results)
% DETECT_ACTIVE_METRICS - Detects which convergence metrics have data or failure flags across scenarios.
%
% Syntax:
%   [metric_names, metric_fields] = detect_active_metrics(results)
%
% Description:
%   Checks Thresholds ('thr'), BCa ('bca'), and Ranking ('rnk') across all scenario
%   structs. Failure flags are OR'd with '~isnan(err)' so methods with a 100% failure
%   rate (all-NaN error vectors) are still retained in summary CSV exports.
%
% Inputs:
%   results - Struct array of per-scenario convergence simulation results containing
%             .thr, .bca, and .rnk sub-structs with .err and .fail arrays.
%
% Outputs:
%   metric_names  - Cell array of display labels ('Thresholds', 'BCa', 'Ranking').
%   metric_fields - Cell array of matching struct field names ('thr', 'bca', 'rnk').
%
% Author: Lukas von Erdmannsdorff

    metric_names = {};
    metric_fields = {};
    if any(arrayfun(@(r) any(~isnan(r.thr.err(:))) || any(~isnan(r.thr.cost(:))) || any(logical(r.thr.fail(:))), results))
        metric_names{end+1} = 'Thresholds';
        metric_fields{end+1} = 'thr';
    end
    if any(arrayfun(@(r) any(~isnan(r.bca.err(:))) || any(~isnan(r.bca.cost(:))) || any(logical(r.bca.fail(:))), results))
        metric_names{end+1} = 'BCa';
        metric_fields{end+1} = 'bca';
    end
    if any(arrayfun(@(r) any(~isnan(r.rnk.err(:))) || any(~isnan(r.rnk.cost(:))) || any(logical(r.rnk.fail(:))), results))
        metric_names{end+1} = 'Ranking';
        metric_fields{end+1} = 'rnk';
    end
end
