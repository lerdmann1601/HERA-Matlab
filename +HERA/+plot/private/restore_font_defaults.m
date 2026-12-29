function restore_font_defaults(orig_axes_font, orig_text_font)
% RESTORE_FONT_DEFAULTS - Restores saved root axes/text font defaults.
%
% Syntax:
%   restore_font_defaults(orig_axes_font, orig_text_font)
%
% Description:
%   Companion RAII callback for set_arial_font_defaults that restores MATLAB's
%   global root font properties when a plot function exits or errors.
%
% Inputs:
%   orig_axes_font - (char) Saved root DefaultAxesFontName value.
%   orig_text_font - (char) Saved root DefaultTextFontName value.
%
% Author: Lukas von Erdmannsdorff

    set(0, 'DefaultAxesFontName', orig_axes_font, 'DefaultTextFontName', orig_text_font);
end
