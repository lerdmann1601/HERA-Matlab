function [orig_axes_font, orig_text_font] = set_arial_font_defaults()
% SET_ARIAL_FONT_DEFAULTS - Temporarily sets root axes/text font defaults to Arial.
%
% Syntax:
%   [orig_axes_font, orig_text_font] = set_arial_font_defaults()
%   cleanup_defaults = onCleanup(@() restore_font_defaults(orig_axes_font, orig_text_font));
%
% Description:
%   Captures the caller's existing root font defaults before switching both
%   DefaultAxesFontName and DefaultTextFontName to 'Arial'. Callers attach the
%   returned values directly to onCleanup so MATLAB's Code Analyzer recognizes
%   RAII lifetime management without requiring '%#ok<NASGU>' suppressions.
%
% Outputs:
%   orig_axes_font - (char) Previous root DefaultAxesFontName value.
%   orig_text_font - (char) Previous root DefaultTextFontName value.
%
% Author: Lukas von Erdmannsdorff

    orig_axes_font = get(0, 'DefaultAxesFontName');
    orig_text_font = get(0, 'DefaultTextFontName');
    set(0, 'DefaultAxesFontName', 'Arial');
    set(0, 'DefaultTextFontName', 'Arial');
end
