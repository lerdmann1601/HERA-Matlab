function render_fixed_placeholder(ax, msg_str, styles)
% RENDER_FIXED_PLACEHOLDER - Renders a themed placeholder tile for fixed (non-bootstrapped) panels.
%
% Syntax:
%   render_fixed_placeholder(ax, msg_str, styles)
%
% Description:
%   Clears ticks and displays a centered, theme-aware informational message using
%   literal text rendering ('Interpreter', 'none') inside an empty [0, 1] axes panel.
%
% Inputs:
%   ax      - (Axes) Target axes handle.
%   msg_str - (char/string) Localized placeholder text.
%   styles  - (struct) Plot style specification from HERA.design.
%
% Outputs:
%   None (renders directly onto ax).
%
% Author: Lukas von Erdmannsdorff

    xlim(ax, [0, 1]);
    ylim(ax, [0, 1]);
    xticks(ax, []);
    yticks(ax, []);
    text(ax, 0.5, 0.5, msg_str, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'FontSize', styles.font.label, 'Color', styles.colors.text, ...
        'Interpreter', 'none');
    box(ax, 'on');
    set(ax, 'Color', styles.colors.background, 'XColor', styles.colors.text, 'YColor', styles.colors.text, ...
        'FontSize', styles.font.tick);
end
