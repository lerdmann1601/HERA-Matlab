function styles = design(plot_theme, num_datasets, has_power_results)
% DESIGN - Defines and returns a structure with all style settings for graphics.
%
% Syntax:
%   styles = design(plot_theme, num_datasets, has_power_results)
%
% Description:
%   This function acts as a central style repository. 
%   It generates a struct containing all color definitions, font sizes, and line/marker styles required for generating plots. 
%   It supports 'light', 'dark', 'colourblind light', and 'colourblind dark' themes selected via the input argument.
%
% Workflow:
%   1. Theme Selection: 
%      Sets base colors (background, text, grid) based on whether 'plot_theme' is 'dark' or 'light'.
%   2. General Design: 
%      Defines global styles for lines, markers, fonts and error bars used across multiple plots.
%   3. Specific Settings & Colourblind Override: 
%      Defines unique color palettes and styles for plots like Win-Loss-Matrix (adjusting for power analysis)
%      and Sankey diagram (trimmed 'turbo' [R2020b+] for standard themes; Okabe-Ito for N <= 7, Paul Tol
%      Discrete Rainbow for 8 <= N <= 23, and Paul Tol Smooth Rainbow 'rainbow_PuRd' for N > 23 in
%      colourblind themes).
%
% Inputs:
%   plot_theme        - String or char defining the theme ('light', 'dark', 'colourblind light', or 'colourblind dark').
%   num_datasets      - Scalar, the number of datasets (required for color palettes).
%   has_power_results - Boolean, true if power analysis results are available.
%
% Outputs:
%   styles            - Structure containing all color, line, marker, and font definitions.
%
% Author: Lukas von Erdmannsdorff

styles = struct();
is_dark_theme = contains(plot_theme, 'dark', 'IgnoreCase', true);
is_colourblind = contains(plot_theme, 'colourblind', 'IgnoreCase', true);

%% Dark Theme
if is_dark_theme
    % Dark Mode
    styles.colors.background = [0 0 0];
    styles.colors.text = [1 1 1];
    styles.colors.convergence = [0.8500 0.3250 0.0980];
    styles.colors.sem_threshold = [0.98, 0.75, 0.2];
    %  Colors 
    styles.colors.p_significant = [0.0, 0.45, 0.74];     % Rich Blue
    styles.colors.p_nonsignificant = [0.85, 0.85, 0.85]; % Light Gray
    styles.colors.holm_threshold = [0.8, 0, 0];          % Strong Red
    styles.colors.intermediate_ci = [0.6, 0.6, 0.6];     % Gray 
    styles.colors.win = [0.1, 0.65, 0.1];
    styles.colors.loss = [0.85, 0.1, 0.1];
    styles.colors.grid_color = [0.45, 0.45, 0.45];
    styles.colors.marker_face = [1 1 1];
    styles.colors.marker_edge = [1 1 1];
    styles.colors.delta_face = [0.3, 0.6, 1.0];
    styles.colors.rel_face = [1.0, 0.5, 0.2];
    styles.colors.bar_face = [0.3, 0.6, 1.0];
    styles.colors.bar_edge = [0.8, 0.8, 0.8];
    styles.colors.kde_line = [0.9, 0.9, 0.9];
    styles.colors.red_marker = [1 0.1 0.1];
    styles.colors.blue_marker = [0.3 0.6 1.0];
    styles.colors.borda = [0.8, 0.8, 0.8];

%% Light Theme
else
    % Light Mode
    styles.colors.background = [1 1 1];
    styles.colors.text = [0 0 0];
    styles.colors.convergence = [0.8500 0.3250 0.0980];
    styles.colors.sem_threshold = [0.9290 0.6940 0.1250];
    styles.colors.p_significant = [0.0, 0.45, 0.74];     % Rich Blue
    styles.colors.p_nonsignificant = [0.85, 0.85, 0.85]; % Light Gray
    styles.colors.holm_threshold = [0.8, 0, 0];          % Strong Red
    styles.colors.intermediate_ci = [0.6, 0.6, 0.6];     % Gray 
    styles.colors.win = [0.1, 0.65, 0.1];
    styles.colors.loss = [0.85, 0.1, 0.1];
    styles.colors.grid_color = [0.5, 0.5, 0.5];
    styles.colors.marker_face = [0 0 0];
    styles.colors.marker_edge = [0 0 0];
    styles.colors.delta_face = [0 0.4470 0.7410];
    styles.colors.rel_face = [0.8500 0.3250 0.0980];
    styles.colors.bar_face = [0 0.4470 0.7410];
    styles.colors.bar_edge = [0.15 0.15 0.15];
    styles.colors.kde_line = [0.2 0.2 0.2];
    styles.colors.red_marker = [1 0 0];
    styles.colors.blue_marker = [0 0.4470 0.7410];
    styles.colors.borda = [0.8, 0.8, 0.8];
end

%% General Design
styles.colors.neutral = styles.colors.p_nonsignificant;

% Line style (color-dependent line/marker definitions are constructed after colourblind overrides below)
styles.line.grid = ':';

% Error Bars 
styles.errorbar.intermediate = {'horizontal', 'LineStyle', 'none', 'Color', styles.colors.intermediate_ci, 'CapSize', 5, 'LineWidth', 1.5};
styles.errorbar.final_rank = {'horizontal', 'LineStyle', '-', 'Color', styles.colors.intermediate_ci, 'LineWidth', 1, 'CapSize', 6};
styles.errorbar.detail_ci = {'horizontal', 'LineStyle', 'none', 'Color', styles.colors.intermediate_ci, 'LineWidth', 1, 'CapSize', 6}; 

% Font sizes remain global
styles.font.title = 12; styles.font.label = 11;
styles.font.tick = 10; styles.font.text = 10; styles.font.small_text = 9;

% Specific settings for Win-Loss-Matrix 
% Four intensity/gray tiers correspond to the four statistical power quartiles [0-25%, 25-50%, 50-75%, 75-100%].
styles.win_loss.intensities = [0.3, 0.45, 0.7, 1.0]; % For good contrast
styles.win_loss.gray_values = [0.15, 0.3, 0.6, 0.9];
styles.win_loss.diag_color  = [0.95, 0.95, 0.95];
styles.win_loss.legend_intensities = styles.win_loss.intensities;
styles.win_loss.legend_gray_values = styles.win_loss.gray_values;

% Override colors if no power analysis was performed
if ~has_power_results
    styles.win_loss.intensities = [1, 1, 1, 1]; % Full colors
    styles.win_loss.gray_values = [0.0, 0.0, 0.0, 0.0]; % Neutral becomes black
end

% Specific settings for Sankey diagram (trimmed Turbo avoids near-black endpoints; requires R2020b+)
styles.sankey.colors = get_standard_sankey_palette(num_datasets);

%% Colourblind Theme Override
styles.is_colourblind = is_colourblind;

if is_colourblind
    if is_dark_theme
        % Override using Okabe-Ito colorblind-friendly palette (Optimized for Dark Background)
        styles.colors.p_significant = [0.34, 0.71, 0.91];     % Sky Blue
        styles.colors.holm_threshold = [0.90, 0.62, 0.0];     % Orange
        styles.colors.win = [0.34, 0.71, 0.91];               % Sky Blue
        styles.colors.loss = [0.90, 0.62, 0.0];               % Orange
        styles.colors.delta_face = [0.34, 0.71, 0.91];        
        styles.colors.bar_face = [0.34, 0.71, 0.91];          
        styles.colors.red_marker = [0.90, 0.62, 0.0];         
        styles.colors.blue_marker = [0.34, 0.71, 0.91];       
        styles.colors.convergence = [0.95, 0.90, 0.25];       % Yellow
        styles.colors.rel_face = [0.95, 0.90, 0.25];          
        
        styles.win_loss.intensities = [0.5, 0.7, 0.85, 1.0];
        styles.win_loss.gray_values = [0.3, 0.5, 0.7, 0.9];
    else
        % Override using Okabe-Ito colorblind-friendly palette (Optimized for Light Background)
        styles.colors.p_significant = [0.0, 0.45, 0.70];      % Blue
        styles.colors.holm_threshold = [0.84, 0.37, 0.0];     % Vermilion
        styles.colors.win = [0.0, 0.45, 0.70];                % Blue
        styles.colors.loss = [0.84, 0.37, 0.0];               % Vermilion
        styles.colors.delta_face = [0.0, 0.45, 0.70];         
        styles.colors.bar_face = [0.0, 0.45, 0.70];           
        styles.colors.red_marker = [0.84, 0.37, 0.0];         
        styles.colors.blue_marker = [0.0, 0.45, 0.70];        
        styles.colors.convergence = [0.90, 0.62, 0.0];        % Orange
        styles.colors.rel_face = [0.90, 0.62, 0.0];           
        
        styles.win_loss.intensities = [0.4, 0.6, 0.8, 1.0];
        styles.win_loss.gray_values = [0.2, 0.4, 0.6, 0.8];
    end

    % Tiered colorblind-safe Sankey palette (Okabe-Ito <= 7, Paul Tol Discrete Rainbow 8..23, Smooth Rainbow > 23)
    styles.sankey.colors = get_colourblind_sankey_palette(num_datasets);
    
    % Adjust contrast for win-loss matrix to maintain optimal readability
    if ~has_power_results
        styles.win_loss.intensities = [1, 1, 1, 1];
        styles.win_loss.gray_values = [0, 0, 0, 0];
    end
    styles.win_loss.legend_intensities = styles.win_loss.intensities;
    styles.win_loss.legend_gray_values = styles.win_loss.gray_values;
end

% Build theme-aware Sankey ribbon styling after all palette overrides so crossing and light bands stay legible
styles.sankey.face_alpha = 0.7;
styles.sankey.edge_alpha = 0.85;
styles.sankey.edge_width = 0.75;
if is_dark_theme
    % Lighten ribbon hue slightly toward white so borders stay crisp on dark backgrounds
    styles.sankey.edge_colors = min(1, styles.sankey.colors * 0.70 + 0.30);
else
    % Darken ribbon hue slightly so light bands (e.g., yellow/lavender) stay crisp on light backgrounds
    styles.sankey.edge_colors = max(0, styles.sankey.colors * 0.65);
end

% Build theme- and colourblind-aware line and marker styles after all color overrides
styles.line.threshold = {styles.line.grid, 'Color', styles.colors.holm_threshold, 'LineWidth', 1.5};
styles.marker.final_rank = {'o', 'MarkerFaceColor', styles.colors.marker_face, 'MarkerEdgeColor', styles.colors.marker_edge, 'MarkerSize', 5};
styles.marker.holm = {'o', 'MarkerFaceColor', styles.colors.holm_threshold, 'MarkerEdgeColor', 'none', 'MarkerSize', 5};

end

function palette = get_standard_sankey_palette(num_datasets)
% GET_STANDARD_SANKEY_PALETTE - Returns unique, non-cyclic Turbo RGB colors for N datasets.
%
% Description:
%   Samples MATLAB's built-in Turbo colormap (Mikhailov, 2019; requires MATLAB R2020b+)
%   across the trimmed sub-range [0.06, 0.94] to avoid near-black dark navy and maroon
%   endpoints while keeping a vibrant, non-cyclic blue-to-red spectrum distinct from
%   the colourblind Okabe-Ito / Paul Tol themes.
%
% Inputs:
%   num_datasets - (double) Non-negative integer count of datasets N.
%
% Outputs:
%   palette      - [N x 3] RGB color matrix in [0, 1].

arguments
    num_datasets (1,1) double {mustBeNonnegative, mustBeInteger}
end

if num_datasets == 0
    palette = zeros(0, 3);
    return;
end

turbo_full = turbo(256);
if num_datasets == 1
    palette = turbo_full(128, :);
else
    t_full  = linspace(0, 1, size(turbo_full, 1));
    t_query = linspace(0.06, 0.94, num_datasets);
    palette = interp1(t_full, turbo_full, t_query, 'linear');
end

end

function palette = get_colourblind_sankey_palette(num_datasets)
% GET_COLOURBLIND_SANKEY_PALETTE - Returns unique, CVD-safe RGB colors for N datasets.
%
% Description:
%   Selects a scientifically validated colorblind-safe palette without repeating colors:
%   - N <= 7:     Canonical Okabe-Ito qualitative palette (Okabe & Ito, 2008).
%   - 8 <= N <= 23: Paul Tol's Discrete Rainbow subsets (Tol, 2021, SRON/EPS/TN/09-002),
%                 used strictly without interpolation per Tol's specification.
%   - N > 23:     Paul Tol's Smooth Rainbow purple-to-red sub-range ('rainbow_PuRd',
%                 22 official stops from #6F4C9B to #DA2222; Tol, 2021), explicitly
%                 designed for continuous linear interpolation without near-white or
%                 near-black contrast loss.
%
% Inputs:
%   num_datasets - (double) Non-negative integer count of datasets N.
%
% Outputs:
%   palette      - [N x 3] RGB color matrix in [0, 1].

arguments
    num_datasets (1,1) double {mustBeNonnegative, mustBeInteger}
end

if num_datasets == 0
    palette = zeros(0, 3);
    return;
end

if num_datasets <= 7
    % Canonical Okabe-Ito qualitative palette (7 non-black colors)
    okabe_ito = [
        0.00, 0.45, 0.70;  % Blue
        0.90, 0.62, 0.00;  % Orange
        0.00, 0.62, 0.45;  % Bluish Green
        0.80, 0.47, 0.65;  % Reddish Purple
        0.34, 0.71, 0.91;  % Sky Blue
        0.84, 0.37, 0.00;  % Vermilion
        0.95, 0.90, 0.25   % Yellow
    ];
    palette = okabe_ito(1:num_datasets, :);
elseif num_datasets <= 23
    % Paul Tol's 29-color Discrete Rainbow master table (SRON/EPS/TN/09-002)
    tol_discrete_master = [
        232, 236, 251;  %  1: #E8ECFB
        217, 204, 227;  %  2: #D9CCE3
        209, 187, 215;  %  3: #D1BBD7
        202, 172, 203;  %  4: #CAACCB
        186, 141, 180;  %  5: #BA8DB4
        174, 118, 163;  %  6: #AE76A3
        170, 111, 158;  %  7: #AA6F9E
        153,  79, 136;  %  8: #994F88
        136,  46, 114;  %  9: #882E72
         25, 101, 176;  % 10: #1965B0
         67, 125, 191;  % 11: #437DBF
         82, 137, 199;  % 12: #5289C7
         97, 149, 207;  % 13: #6195CF
        123, 175, 222;  % 14: #7BAFDE
         78, 178, 101;  % 15: #4EB265
        144, 201, 135;  % 16: #90C987
        202, 224, 171;  % 17: #CAE0AB
        247, 240,  86;  % 18: #F7F056
        247, 203,  69;  % 19: #F7CB45
        246, 193,  65;  % 20: #F6C141
        244, 167,  54;  % 21: #F4A736
        241, 147,  45;  % 22: #F1932D
        238, 128,  38;  % 23: #EE8026
        232,  96,  28;  % 24: #E8601C
        230,  85,  24;  % 25: #E65518
        220,   5,  12;  % 26: #DC050C
        165,  23,  14;  % 27: #A5170E
        114,  25,  14;  % 28: #72190E
         66,  21,  10   % 29: #42150A
    ] / 255;

    % Official non-interpolated subset indices for N = 8..23 (indexed by num_datasets - 7)
    tol_subsets = {
        [9, 10, 14, 15, 17, 18, 22, 26];                                                                  %  8
        [3, 9, 10, 14, 15, 17, 19, 23, 26];                                                               %  9
        [3, 9, 10, 12, 14, 15, 17, 19, 23, 26];                                                           % 10
        [3, 6, 9, 10, 12, 14, 15, 17, 19, 23, 26];                                                        % 11
        [3, 6, 9, 10, 12, 14, 15, 16, 17, 19, 23, 26];                                                    % 12
        [3, 6, 9, 10, 12, 14, 15, 16, 17, 18, 20, 23, 26];                                                % 13
        [3, 6, 9, 10, 12, 14, 15, 16, 17, 18, 20, 23, 26, 28];                                            % 14
        [1, 4, 7, 9, 10, 12, 14, 15, 16, 17, 18, 20, 23, 26, 28];                                         % 15
        [1, 4, 7, 9, 10, 11, 13, 14, 15, 16, 17, 18, 20, 23, 26, 28];                                     % 16
        [1, 4, 7, 9, 10, 11, 13, 14, 15, 16, 17, 18, 20, 22, 24, 26, 28];                                 % 17
        [1, 4, 7, 9, 10, 11, 13, 14, 15, 16, 17, 18, 20, 22, 24, 26, 27, 28];                             % 18
        [1, 4, 7, 9, 10, 11, 13, 14, 15, 16, 17, 18, 19, 21, 23, 25, 26, 27, 28];                         % 19
        [1, 2, 4, 6, 8, 9, 10, 11, 13, 14, 15, 16, 17, 18, 19, 21, 23, 25, 26, 28];                       % 20
        [1, 2, 4, 5, 7, 8, 9, 10, 11, 13, 14, 15, 16, 17, 18, 19, 21, 23, 25, 26, 28];                    % 21
        [1, 2, 4, 5, 7, 8, 9, 10, 11, 13, 14, 15, 16, 17, 18, 19, 21, 23, 25, 26, 27, 28];                % 22
        [1, 2, 4, 5, 7, 8, 9, 10, 11, 13, 14, 15, 16, 17, 18, 19, 21, 23, 25, 26, 27, 28, 29]             % 23
    };
    palette = tol_discrete_master(tol_subsets{num_datasets - 7}, :);
else
    % Paul Tol's Smooth Rainbow purple-to-red sub-range ('rainbow_PuRd', 22 anchor stops)
    tol_smooth_purd = [
        111,  76, 155;  %  1: #6F4C9B
         96,  89, 169;  %  2: #6059A9
         85, 104, 184;  %  3: #5568B8
         78, 121, 197;  %  4: #4E79C5
         77, 138, 198;  %  5: #4D8AC6
         78, 150, 188;  %  6: #4E96BC
         84, 158, 179;  %  7: #549EB3
         89, 165, 169;  %  8: #59A5A9
         96, 171, 158;  %  9: #60AB9E
        105, 177, 144;  % 10: #69B190
        119, 183, 125;  % 11: #77B77D
        140, 188, 104;  % 12: #8CBC68
        166, 190,  84;  % 13: #A6BE54
        190, 188,  72;  % 14: #BEBC48
        209, 181,  65;  % 15: #D1B541
        221, 170,  60;  % 16: #DDAA3C
        228, 156,  57;  % 17: #E49C39
        231, 140,  53;  % 18: #E78C35
        230, 121,  50;  % 19: #E67932
        228,  99,  45;  % 20: #E4632D
        223,  72,  40;  % 21: #DF4828
        218,  34,  34   % 22: #DA2222
    ] / 255;

    t_anchor = linspace(0, 1, size(tol_smooth_purd, 1));
    t_query  = linspace(0, 1, num_datasets);
    palette  = interp1(t_anchor, tol_smooth_purd, t_query, 'linear');
end

end