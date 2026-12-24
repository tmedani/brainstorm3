classdef bst_web_zoom < matlab.mixin.SetGet
% BST_WEB_ZOOM: Object returned by zoom(hFig), see zoom.m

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
    Motion = 'both';
    Enable = 'off';
    Direction = 'in';
end
methods
    function obj = bst_web_zoom(hFig)
        obj.FigureHandle = hFig;
    end
    function setAxes3DPanAndZoomStyle(obj, hAxes, style) %#ok<INUSD>
    end
    function setAllowAxesZoom(obj, hAxes, value) %#ok<INUSD>
    end
    function setAxesZoomMotion(obj, hAxes, value) %#ok<INUSD>
    end
end
end
