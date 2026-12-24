classdef bst_web_object < handle
% BST_WEB_OBJECT: Graphics object (figure, axes, line...) of the interface in a web browser.
%
% MATLAB has no graphics without Java (-nojvm). The functions of this folder replace figure, axes, line, set, get...:
% the display functions of Brainstorm do not change, and the browser draws the objects.
% The handles are numbers, as in the versions of MATLAB before 2014: see bst_web_handles.m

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
    H         = 0;          % Handle
    Type      = '';
    Parent    = 0;          % Handle of the parent
    Children  = [];         % Handles of the children, the last created is the first
    P         = struct();   % Properties: names in lower case
    App       = struct();   % Application data
    Changed   = {};         % Names of the properties that the browser does not know yet
    IsDirty   = false;
    IsSent    = false;      % The browser knows this object
    IsDeleting = false;
    LastSize  = [];         % Figure: last size confirmed by the browser, for ResizeFcn
    Calc      = [];         % Axes: last limits, ticks and camera sent to the browser, see bst_web_draw.m
end
end
