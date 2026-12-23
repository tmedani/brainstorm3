function varargout = panel_nodelist(action, nodelistName, items, varargin) %#ok<INUSD>
% PANEL_NODELIST: Lists of files to process, for Brainstorm in a web browser: the list Process1 is in the page.
%
% USAGE:  panel_nodelist('AddNodes',  nodelistName, bstNodes)
%         panel_nodelist('AddFiles',  nodelistName, FileNames)
%         panel_nodelist('ResetList', nodelistName)
%
% This folder is in the path only for the web interface: on the desktop, this is toolbox/gui/panel_nodelist.m.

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

varargout = cell(1, nargout);
if ~ismember(action, {'AddNodes', 'AddFiles', 'ResetList'})
    return;
end
if ~strcmpi(nodelistName, 'Process1')
    if ~strcmp(action, 'ResetList')
        bst_web('NotAvailable', '"Process2"');
    end
    return;
end
switch (action)
    case 'AddNodes'
        nodes = num2cell(items);
    case 'AddFiles'
        if ischar(items)
            items = {items};
        end
        nodes = cell(1, length(items));
        bst_web_tree('SetMode', 'StudiesSubj');
        for i = 1:length(items)
            nodes{i} = panel_protocols('GetNode', [], items{i});
        end
        nodes = nodes(~cellfun(@isempty, nodes));
    case 'ResetList'
        bst_web('Send', 'process.reset', struct());
        return;
end
% Update the identifiers of the nodes
bst_web_tree('GetIndex');
bst_web('Send', 'process.add', struct('ids', {cellfun(@(c)c.WebId, nodes, 'UniformOutput', 0)}));
end
