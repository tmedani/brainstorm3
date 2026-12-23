function varargout = gui_mainfcn(gui_State, varargin)
% GUI_MAINFCN: Replaces the function of MATLAB for the interface in a web browser: creates the figure saved in a .fig file.
%
% Only for the windows created with GUIDE: mri_editMask.m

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

% Description of the figure
sFile = load([which_file(gui_State.gui_Name) '.fig'], '-mat');
hFig = Create(sFile.hgS_070000, 0);
% Handles of all the objects
handles = struct();
for h = [hFig, findall(hFig)']
    tag = get(h, 'Tag');
    if isvarname(tag)
        handles.(tag) = h;
    end
end
guidata(hFig, handles);
% Initialization
gui_State.gui_OpeningFcn(hFig, [], handles, varargin{:});
if ishandle(hFig)
    set(hFig, 'Visible', 'on');
    [varargout{1:nargout}] = gui_State.gui_OutputFcn(hFig, [], guidata(hFig));
end
end

function fileName = which_file(name)
    [filePath, fileName] = fileparts(which(name));
    fileName = fullfile(filePath, fileName);
end

function h = Create(s, hParent)
    objType = strrep(s.type, 'uitools.', '');
    P = bst_web_defaults(objType);
    args = {};
    for name = fieldnames(s.properties)'
        value = s.properties.(name{1});
        % Ignored: properties that do not exist here, handles of the saved figure
        if ~isfield(P, lower(name{1})) || ismember(lower(name{1}), {'selectedobject', 'visible', 'createfcn', 'filename'})
            continue;
        end
        args(end+1:end+2) = {name{1}, value};
    end
    if strcmp(objType, 'figure')
        args = [args, {'Visible', 'off'}];
    end
    h = bst_web_create(objType, args, hParent);
    % The labels of the axes are created with the axes
    if strcmp(objType, 'axes')
        return;
    end
    for i = 1:numel(s.children)
        Create(s.children(i), h);
    end
    % Selected button
    if isfield(P, 'selectedobject')
        for hButton = get(h, 'Children')'
            if isequal(get(hButton, 'Value'), 1)
                set(h, 'SelectedObject', hButton);
            end
        end
    end
end
