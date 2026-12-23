classdef GraphicsEnvironment < handle
% GRAPHICSENVIRONMENT: Replaces java.awt.GraphicsEnvironment in the web interface (size of the screen).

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

methods (Static)
    function jEnv = getLocalGraphicsEnvironment()
        jEnv = java.awt.GraphicsEnvironment();
    end
end
methods
    function jBounds = getMaximumWindowBounds(this) %#ok<MANU>
        jSize = java.awt.Toolkit.getDefaultToolkit().getScreenSize();
        jBounds = java.awt.Rectangle(0, 0, jSize.width, jSize.height);
    end
    function value = isHeadless(this) %#ok<MANU>
        value = false;
    end
end
end
