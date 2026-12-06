function [eff_scale_w, eff_scale_h] = set_figure_size(h_fig, scale_w, scale_h, base_size_in)
% SET_FIGURE_SIZE - Configures deterministic, DPI-independent physical figure dimensions.
%
% Syntax:
%   HERA.plot.set_figure_size(h_fig)
%   HERA.plot.set_figure_size(h_fig, scale_w, scale_h)
%   [eff_scale_w, eff_scale_h] = HERA.plot.set_figure_size(h_fig, scale_w, scale_h, base_size_in)
%
% Description:
%   Sets both the figure Position (in physical inches) and synchronized PaperSize /
%   PaperPosition properties so that tiledlayout spacing and font-to-axes proportions
%   remain identical across displays (standard, macOS Retina, Windows HiDPI), MATLAB
%   Desktop, headless batch runs, Standalone Runtime, and the Python interface.
%
%   Using physical inches ('Units', 'inches') decouples layout geometry from arbitrary
%   DefaultFigurePosition pixel dimensions and ScreenPixelsPerInch scaling, preventing
%   subplot collapse on high-DPI displays or small default figure windows while
%   remaining compatible with MATLAB R2020b+. Dimensions are defensively capped at
%   48 inches (14,400 px at 300 DPI) to prevent GPU/renderer texture overflow on
%   extreme inputs.
%
% Inputs:
%   h_fig        - (matlab.ui.Figure) Handle to the target figure.
%   scale_w      - (double, optional) Width multiplier >= 1.0 (Default: 1.0).
%   scale_h      - (double, optional) Height multiplier >= 1.0 (Default: 1.0).
%   base_size_in - (1x2 double, optional) Base [width, height] in inches (Default: [11.5, 7.2]).
%
% Outputs:
%   eff_scale_w  - (double) Effective width multiplier actually applied after bounds clamping.
%   eff_scale_h  - (double) Effective height multiplier actually applied after bounds clamping.
%
% Author: Lukas von Erdmannsdorff

arguments
    h_fig (1,1) matlab.ui.Figure
    scale_w (1,1) double {mustBeFinite, mustBePositive} = 1.0
    scale_h (1,1) double {mustBeFinite, mustBePositive} = 1.0
    base_size_in (1,2) double {mustBeFinite, mustBePositive} = [11.5, 7.2]
end

% Clamp scaling factors to at least 1.0 and cap final dimensions to 48 inches
% (14,400 px at 300 DPI) to prevent renderer texture/memory limits on extreme inputs.
max_dim_in = 48.0;
scale_w = max(1.0, scale_w);
scale_h = max(1.0, scale_h);

fig_w = min(max_dim_in, base_size_in(1) * scale_w);
fig_h = min(max_dim_in, base_size_in(2) * scale_h);

eff_scale_w = fig_w / base_size_in(1);
eff_scale_h = fig_h / base_size_in(2);

% Enforce physical inch units for Position so font points (1/72 in) keep a constant
% ratio to figure dimensions regardless of ScreenPixelsPerInch or DefaultFigurePosition.
set(h_fig, 'Units', 'inches');
set(h_fig, 'Position', [0.5, 0.5, fig_w, fig_h]);

% Keep PaperSize, PaperPosition, and hardcopy background synchronized with Position
% so manual print/saveas calls preserve dark themes and exact figure aspect ratios.
set(h_fig, 'InvertHardcopy', 'off');
set(h_fig, 'PaperUnits', 'inches');
set(h_fig, 'PaperSize', [fig_w, fig_h]);
set(h_fig, 'PaperPosition', [0, 0, fig_w, fig_h]);

% Flush the figure resize synchronously so MATLAB's asynchronous figure renderer
% (e.g., R2025b JS figures on cold start) commits the physical dimensions before
% tiledlayout computes axes geometry or exportgraphics captures the figure.
drawnow;

end
