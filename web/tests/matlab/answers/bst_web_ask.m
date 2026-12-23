function [res, isCancel, fileFilter] = bst_web_ask(msgType, msg, msgTitle, varargin)
% BST_WEB_ASK: Answers to the questions of Brainstorm for test_menus.m.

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

if (nargin < 3)
    msgTitle = '';
end
if strcmpi(msgType, 'file')
    msg = [msg, ' ', msgTitle];
end
if iscell(msg)
    msg = strjoin(cellfun(@char, msg(:)', 'UniformOutput', 0), ' / ');
end
fprintf('BST> %s: %s\n', msgType, regexprep(str_striptag(msg), '\s+', ' '));
res = [];
fileFilter = [];
isCancel = ~isequal(getappdata(groot, 'TestAnswers'), 'default');
opt = [varargin, cell(1, 2)];
switch lower(msgType)
    case {'error', 'errorhelp', 'warning', 'msgbox'}
        res = 1;
        isCancel = 0;
    case 'confirm'
        res = double(~isCancel);
    case 'file'
        isCancel = 1;
    otherwise
        if isCancel
            return;
        end
        switch lower(msgType)
            case 'question'
                if ~isempty(opt{2})
                    res = opt{2};
                elseif ~isempty(opt{1})
                    res = opt{1}{1};
                else
                    res = 'Yes';
                end
            case 'input'
                res = opt{1};
                if isnumeric(res)
                    res = num2str(res);
                end
            case 'checkbox'
                res = double(opt{2});
            case 'radio'
                res = max([1, opt{2}]);
            case 'combo'
                res = opt{2};
                if isempty(res)
                    res = opt{1}{1};
                end
            otherwise
                isCancel = 1;
        end
end
end
