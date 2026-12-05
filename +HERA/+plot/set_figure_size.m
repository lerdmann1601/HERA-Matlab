function set_figure_size(h_fig, scale_w, scale_h, base_size_in)
% SET_FIGURE_SIZE - Configures deterministic, DPI-independent physical figure dimensions.
%
% Syntax:
%   HERA.plot.set_figure_size(h_fig)
%   HERA.plot.set_figure_size(h_fig, scale_w, scale_h)
%   HERA.plot.set_figure_size(h_fig, scale_w, scale_h, base_size_in)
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
%   remaining compatible with MATLAB R2020a+.
%
% Inputs:
%   h_fig        - (matlab.ui.Figure) Handle to the target figure.
%   scale_w      - (double, optional) Width multiplier >= 1.0 (Default: 1.0).
%   scale_h      - (double, optional) Height multiplier >= 1.0 (Default: 1.0).
%   base_size_in - (1x2 double, optional) Base [width, height] in inches (Default: [11.5, 7.2]).
%
% Author: Lukas von Erdmannsdorff

arguments
    h_fig (1,1) matlab.ui.Figure
    scale_w (1,1) double {mustBeFinite, mustBePositive} = 1.0
    scale_h (1,1) double {mustBeFinite, mustBePositive} = 1.0
    base_size_in (1,2) double {mustBeFinite, mustBePositive} = [11.5, 7.2]
end

% Clamp scaling factors to at least 1.0 so figures never shrink below baseline readability.
scale_w = max(1.0, scale_w);
scale_h = max(1.0, scale_h);

fig_w = base_size_in(1) * scale_w;
fig_h = base_size_in(2) * scale_h;

% Enforce physical inch units for Position so font points (1/72 in) keep a constant
% ratio to figure dimensions regardless of ScreenPixelsPerInch or DefaultFigurePosition.
set(h_fig, 'Units', 'inches');
set(h_fig, 'Position', [0.5, 0.5, fig_w, fig_h]);

% Keep PaperSize and PaperPosition synchronized for consistent PDF export.
set(h_fig, 'PaperUnits', 'inches');
set(h_fig, 'PaperSize', [12.0 * scale_w, 9.5 * scale_h]);
set(h_fig, 'PaperPosition', [0, 0, 12.0 * scale_w, 9.5 * scale_h]);

% Flush the figure resize synchronously so MATLAB's asynchronous figure renderer
% (e.g., R2025b JS figures on cold start) commits the physical dimensions before
% tiledlayout computes axes geometry or exportgraphics captures the figure.
drawnow;

end
