function cleanup_obj = set_arial_font_defaults()
% SET_ARIAL_FONT_DEFAULTS - Temporarily sets root axes/text font defaults to Arial.
%
% Syntax:
%   cleanup_obj = set_arial_font_defaults()
%
% Outputs:
%   cleanup_obj - onCleanup handle that restores previous font defaults when cleared/exited.
%
% Author: Lukas von Erdmannsdorff

    orig_axes_font = get(0, 'DefaultAxesFontName');
    orig_text_font = get(0, 'DefaultTextFontName');
    cleanup_obj = onCleanup(@() restore_font_defaults(orig_axes_font, orig_text_font));
    set(0, 'DefaultAxesFontName', 'Arial');
    set(0, 'DefaultTextFontName', 'Arial');
end
