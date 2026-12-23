classdef Box < javax.swing.JComponent
% BOX: Stand-in for javax.swing.Box when MATLAB runs without Java (web interface).
% Empty space between the components.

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
    Glue = false;
end
methods (Static)
    function jBox = createHorizontalGlue()
        jBox = javax.swing.Box();
        jBox.Glue = true;
    end
    function jBox = createVerticalGlue()
        jBox = javax.swing.Box();
        jBox.Glue = true;
    end
    function jBox = createHorizontalStrut(n)
        jBox = javax.swing.Box();
        jBox.Size = java.awt.Dimension(n, 1);
    end
    function jBox = createVerticalStrut(n)
        jBox = javax.swing.Box();
        jBox.Size = java.awt.Dimension(1, n);
    end
    function jBox = createRigidArea(jSize)
        jBox = javax.swing.Box();
        jBox.Size = jSize;
    end
end
end
