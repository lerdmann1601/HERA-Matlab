function lang = get_language()
% GET_LANGUAGE - Loads the default English language structure from an external JSON file.
%
% Syntax:
%   lang = get_language()
%
% Description:
%   This function loads the default language file ('en.json') from the 'language' subfolder. 
%   It is designed to work seamlessly in both the MATLAB development environment and in a compiled runtime application. 
%   By centralizing text strings in a JSON file, this approach ensures the application is easy to maintain. 
%   It can be extended to support other languages in the future.
%
% Workflow:
%   1. Delegate to HERA.start.Utils.language_code('en') and map FileNotFound to
%      the public HERA:Language:DefaultFileNotFound identifier (preserving searched paths).
%
% Outputs:
%   lang - A struct containing all localized text strings for the English language.
%
% Author: Lukas von Erdmannsdorff

%% 1. Delegate to Centralized Language Loader
    % Preserves the public HERA:Language:DefaultFileNotFound error ID while
    % reusing the single deployment-aware JSON loader in HERA.start.Utils.
    try
        lang = HERA.start.Utils.language_code('en');
    catch ME
        if strcmp(ME.identifier, 'HERA:Language:FileNotFound')
            error('HERA:Language:DefaultFileNotFound', '%s', ME.message);
        end
        rethrow(ME);
    end
end
