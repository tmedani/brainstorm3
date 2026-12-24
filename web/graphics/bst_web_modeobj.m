classdef bst_web_modeobj < matlab.mixin.SetGet
% BST_WEB_MODEOBJ: Object returned by pan(hFig), rotate3d(hFig), datacursormode(hFig), see bst_web_mode.m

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

properties
    FigureHandle = [];
    Enable = 'off';
    Motion = 'both';
    UseLegacyExplorationModes = 'off';
    RotateStyle = 'orbit';
    ButtonDownFilter = [];
    ActionPreCallback = [];
    ActionPostCallback = [];
    UpdateFcn = [];
    DisplayStyle = 'datatip';
    SnapToDataVertex = 'on';
    UIContextMenu = [];
end
methods
    function obj = bst_web_modeobj(hFig)
        obj.FigureHandle = hFig;
    end
    function setAllowAxesPan(obj, hAxes, value) %#ok<INUSD>
    end
    function setAxesPanMotion(obj, hAxes, value) %#ok<INUSD>
    end
    function setAxesPanConstraint(obj, hAxes, value) %#ok<INUSD>
    end
    function setAllowAxesRotate(obj, hAxes, value) %#ok<INUSD>
    end
    function info = getCursorInfo(obj) %#ok<MANU>
        info = [];
    end
    function removeAllDataCursors(obj) %#ok<MANU>
    end
    function updateDataCursors(obj) %#ok<MANU>
    end
    function hTip = createDatatip(obj, hTarget) %#ok<INUSD>
        hTip = [];
    end
end
end
