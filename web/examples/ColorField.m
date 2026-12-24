classdef ColorField < javax.swing.JComponent
% COLORFIELD: Button that selects a color, only in the web interface.
%
% USAGE:  jColor = org.brainstorm.web.ColorField([1 0 0]);
%         java_setcb(jColor, 'ActionPerformedCallback', @(h,ev)disp(jColor.getColor()));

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
    RGB = [0 0 0];
end
methods
    function this = ColorField(RGB)
        this.RGB = RGB;
    end
    function RGB = getColor(this)
        RGB = this.RGB;
    end
    function setColor(this, RGB)
        this.RGB = RGB;
        % The page receives the new state of this control
        this.touch();
    end
end
end
