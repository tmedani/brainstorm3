function varargout = gui_layout(action, varargin)
% GUI_LAYOUT: Replaces toolbox/gui/gui_layout.m for the interface in a web browser.
%
% The browser places the figures: the functions that move the windows have nothing to do.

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

global GlobalData;
varargout = cell(1, nargout);
switch (action)
    case 'GetDecorationSize'
        varargout{1} = [0 0 0 0 0 0];
    case 'GetScreenClientArea'
        varargout{1} = GlobalData.Program.ScreenDef;
    case 'GetScreenBrainstormAreas'
        % [jBstArea, FigArea, nbScreens, jFigArea, jInsets]
        ScreenDef = GlobalData.Program.ScreenDef;
        out = {java.awt.Rectangle(0,0,0,0), ScreenDef(1).matlabPos, 1, ScreenDef(1).javaPos, ScreenDef(1).screenInsets};
        varargout = out(1:max(1,nargout));
    case 'PositionFigure'
        % (hFigure, figArea, decorationSize): keep the size only
        pos = get(varargin{1}, 'Position');
        set(varargin{1}, 'Position', [pos(1:2), varargin{2}(3:4)]);
end
end
