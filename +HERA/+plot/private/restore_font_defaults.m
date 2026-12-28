function restore_font_defaults(orig_axes_font, orig_text_font)
% RESTORE_FONT_DEFAULTS - Restores saved root axes/text font defaults.
%
% Syntax:
%   restore_font_defaults(orig_axes_font, orig_text_font)
%
% Author: Lukas von Erdmannsdorff

    set(0, 'DefaultAxesFontName', orig_axes_font, 'DefaultTextFontName', orig_text_font);
end
