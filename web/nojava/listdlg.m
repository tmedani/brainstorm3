function [iSel, isOk] = listdlg(varargin)
% LISTDLG: Choice of one or several items of a list.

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

s = struct('liststring', {{}}, 'promptstring', '', 'selectionmode', 'multiple', 'initialvalue', 1, 'name', '');
for i = 1:2:nargin
    s.(lower(varargin{i})) = varargin{i+1};
end
items = cellstr(s.liststring);
msg   = s.promptstring;
if iscell(msg)
    msg = sprintf('%s\n', msg{:});
end
if strcmpi(s.selectionmode, 'single')
    [iSel, isCancel] = bst_web_ask('radio', msg, s.name, items, s.initialvalue);
else
    isSel = false(1, length(items));
    isSel(s.initialvalue) = true;
    [isSel, isCancel] = bst_web_ask('checkbox', msg, s.name, items, isSel);
    iSel = find(isSel);
end
isOk = double(~isCancel && ~isempty(iSel));
if ~isOk
    iSel = [];
end
end
