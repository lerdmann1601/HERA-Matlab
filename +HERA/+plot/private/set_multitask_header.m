function set_multitask_header(tcl, main_title, sub_title, styles, top_gap_pt, bottom_gap_pt)
% SET_MULTITASK_HEADER - Applies consistently spaced title and subtitle headers to a tiledlayout.
%
% Syntax:
%   set_multitask_header(tcl, main_title, sub_title, styles)
%   set_multitask_header(tcl, main_title, sub_title, styles, top_gap_pt, bottom_gap_pt)
%
% Description:
%   Sets a bold main title and normal-weight subtitle on a MATLAB tiledlayout with explicit,
%   publication-grade vertical breathing room both between the main title and subtitle and
%   between the subtitle and the underlying plots/headers. Escapes all TeX special characters
%   defensively so arbitrary localized strings render literally while preserving exact spacing.
%
% Inputs:
%   tcl           - (matlab.graphics.layout.TiledChartLayout) Target tiled layout.
%   main_title    - (char/string) Main figure title line.
%   sub_title     - (char/string) Descriptive subtitle line beneath the main title.
%   styles        - (struct) Style definitions from HERA.design.
%   top_gap_pt    - (double, optional) Vertical gap in points between title and subtitle (default: 6).
%   bottom_gap_pt - (double, optional) Vertical gap in points below subtitle (default: 10).
%
% Author: Lukas von Erdmannsdorff

    arguments
        tcl (1,1)
        main_title {mustBeTextScalar}
        sub_title {mustBeTextScalar}
        styles (1,1) struct
        top_gap_pt (1,1) double {mustBePositive} = 6
        bottom_gap_pt (1,1) double {mustBePositive} = 10
    end

    main_tex = escape_tex_literal(char(main_title));
    sub_tex  = escape_tex_literal(char(sub_title));

    title(tcl, main_tex, ...
        'FontSize', styles.font.title, 'FontWeight', 'bold', ...
        'Color', styles.colors.text, 'Interpreter', 'tex');

    % Insert exact point-sized spacer lines above and below the subtitle for clean vertical rhythm.
    sub_formatted = sprintf('\\fontsize{%.0f} \\newline\\fontsize{%.0f}%s\\newline\\fontsize{%.0f} ', ...
        top_gap_pt, styles.font.text, sub_tex, bottom_gap_pt);
    subtitle(tcl, sub_formatted, ...
        'FontSize', styles.font.text, 'Color', styles.colors.text, 'Interpreter', 'tex');
end

function out = escape_tex_literal(str)
% ESCAPE_TEX_LITERAL - Escapes TeX control characters so strings render strictly verbatim.
%
% Inputs:
%   str - (char) Raw text string.
%
% Outputs:
%   out - (char) TeX-escaped string safe for MATLAB's 'tex' interpreter.
    out = strrep(str, '\', '\\');
    out = strrep(out, '{', '\{');
    out = strrep(out, '}', '\}');
    out = strrep(out, '_', '\_');
    out = strrep(out, '^', '\^');
end
