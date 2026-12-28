function [metric_names, metric_fields] = detect_active_metrics(results)
% DETECT_ACTIVE_METRICS - Detects which convergence metrics have data or failure flags across scenarios.
%
% Syntax:
%   [metric_names, metric_fields] = detect_active_metrics(results)
%
% Author: Lukas von Erdmannsdorff

    metric_names = {};
    metric_fields = {};
    if any(arrayfun(@(r) any(~isnan(r.thr.err(:))) || any(logical(r.thr.fail(:))), results))
        metric_names{end+1} = 'Thresholds';
        metric_fields{end+1} = 'thr';
    end
    if any(arrayfun(@(r) any(~isnan(r.bca.err(:))) || any(logical(r.bca.fail(:))), results))
        metric_names{end+1} = 'BCa';
        metric_fields{end+1} = 'bca';
    end
    if any(arrayfun(@(r) any(~isnan(r.rnk.err(:))) || any(logical(r.rnk.fail(:))), results))
        metric_names{end+1} = 'Ranking';
        metric_fields{end+1} = 'rnk';
    end
end
