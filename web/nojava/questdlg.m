function res = questdlg(question, wndTitle, varargin)
% QUESTDLG: Question with 1 to 3 buttons.
%
% USAGE:  res = questdlg(question, wndTitle, button1, button2, button3, default)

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

if (nargin < 2)
    wndTitle = '';
end
if (length(varargin) >= 2)
    buttons = varargin(1:end-1);
    default = varargin{end};
elseif ~isempty(varargin)
    buttons = {'Yes', 'No', 'Cancel'};
    default = varargin{1};
else
    buttons = {'Yes', 'No', 'Cancel'};
    default = 'Yes';
end
if iscell(question)
    question = sprintf('%s\n', question{:});
end
[res, isCancel] = bst_web_ask('question', question, wndTitle, buttons, default);
if isCancel || isempty(res)
    res = '';
end
end
