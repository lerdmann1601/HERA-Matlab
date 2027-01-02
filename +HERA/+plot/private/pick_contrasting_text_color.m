function [txt_rgb, lum] = pick_contrasting_text_color(bg_rgb)
% PICK_CONTRASTING_TEXT_COLOR - Selects black or white maximizing WCAG sRGB contrast ratio.
%
% Syntax:
%   txt_rgb = pick_contrasting_text_color(bg_rgb)
%   [txt_rgb, lum] = pick_contrasting_text_color(bg_rgb)
%
% Description:
%   Computes the WCAG 2.x linearized relative luminance of an sRGB color triplet in [0, 1]
%   and returns either pure white [1 1 1] or pure black [0 0 0], whichever provides the higher
%   contrast ratio against bg_rgb. Also returns the scalar relative luminance so callers can
%   detect dark vs. light themes consistently without duplicating luminance formulas.
%
% Inputs:
%   bg_rgb  - [1 x 3] Background sRGB triplet in [0, 1].
%
% Outputs:
%   txt_rgb - [1 x 3] Optimal foreground text color ([0 0 0] or [1 1 1]).
%   lum     - (double) Linearized relative luminance of bg_rgb in [0, 1].
%
% Author: Lukas von Erdmannsdorff

    lin = bg_rgb / 12.92;
    hi = bg_rgb > 0.03928;
    lin(hi) = ((bg_rgb(hi) + 0.055) / 1.055) .^ 2.4;
    lum = 0.2126 * lin(1) + 0.7152 * lin(2) + 0.0722 * lin(3);

    contrast_white = 1.05 / (lum + 0.05);
    contrast_black = (lum + 0.05) / 0.05;
    if contrast_white >= contrast_black
        txt_rgb = [1, 1, 1];
    else
        txt_rgb = [0, 0, 0];
    end
end
