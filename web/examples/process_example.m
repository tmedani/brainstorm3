function varargout = process_example( varargin )
% PROCESS_EXAMPLE: Example of a process with options. Brainstorm creates the form from the list of options.
%
% To try it, copy this file to the folder "process" of your user folder:
% copyfile(fullfile(bst_get('BrainstormHomeDir'), 'web', 'examples', 'process_example.m'), bst_get('UserProcessDir'))
% See web/DEVELOP.md

% @=============================================================================
% This function is part of the Brainstorm software:
% https://neuroimage.usc.edu/brainstorm
% 
% Copyright (c) University of Southern California & McGill University
% This software is distributed under the terms of the GNU General Public License
% as published by the Free Software Foundation. Further details on the GPLv3
% license can be found at http://www.gnu.org/copyleft/gpl.html.
% 
% FOR RESEARCH PURPOSES ONLY. THE SOFTWARE IS PROVIDED "AS IS," AND THE
% UNIVERSITY OF SOUTHERN CALIFORNIA AND ITS COLLABORATORS DO NOT MAKE ANY
% WARRANTY, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO WARRANTIES OF
% MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE, NOR DO THEY ASSUME ANY
% LIABILITY OR RESPONSIBILITY FOR THE USE OF THIS SOFTWARE.
%
% For more information type "brainstorm license" at command prompt.
% =============================================================================@
%
% Authors: Takfarinas Medani, 2026

eval(macro_method);
end


%% ===== GET DESCRIPTION =====
function sProcess = GetDescription() %#ok<DEFNU>
    % Name in the menu, and place in the menu
    sProcess.Comment     = 'Example: gain and offset';
    sProcess.FileTag     = 'example';
    sProcess.Category    = 'Filter';
    sProcess.SubGroup    = 'Pre-process';
    sProcess.Index       = 76;
    sProcess.Description = '';
    % Files
    sProcess.InputTypes  = {'data', 'matrix'};
    sProcess.OutputTypes = {'data', 'matrix'};
    sProcess.nInputs     = 1;
    sProcess.nMinFiles   = 1;
    % Number: {value, unit, number of decimals}
    sProcess.options.gain.Comment = 'Gain: ';
    sProcess.options.gain.Type    = 'value';
    sProcess.options.gain.Value   = {2, '', 1};
    % List: {value of the selected element, {names; values}}
    sProcess.options.sign.Comment = 'Sign: ';
    sProcess.options.sign.Type    = 'combobox_label';
    sProcess.options.sign.Value   = {'keep', {'Keep the sign', 'Change the sign'; 'keep', 'change'}};
    % Check box. The controls of the class "Limit" are enabled only when it is selected
    sProcess.options.islimit.Comment    = 'Limit the values';
    sProcess.options.islimit.Type       = 'checkbox';
    sProcess.options.islimit.Value      = 0;
    sProcess.options.islimit.Controller = 'Limit';
    sProcess.options.limit.Comment = 'Maximum: ';
    sProcess.options.limit.Type    = 'value';
    sProcess.options.limit.Value   = {5, 'uV', 1};
    sProcess.options.limit.Class   = 'Limit';
end


%% ===== FORMAT COMMENT =====
function Comment = FormatComment(sProcess) %#ok<DEFNU>
    Comment = sprintf('Example: gain %g', sProcess.options.gain.Value{1});
end


%% ===== RUN =====
function sInput = Run(sProcess, sInput) %#ok<DEFNU>
    gain = sProcess.options.gain.Value{1};
    if strcmp(sProcess.options.sign.Value{1}, 'change')
        gain = -gain;
    end
    sInput.A = gain * sInput.A;
    if sProcess.options.islimit.Value
        limit = sProcess.options.limit.Value{1} * 1e-6;
        sInput.A = max(min(sInput.A, limit), -limit);
    end
    sInput.CommentTag = sProcess.FileTag;
end
