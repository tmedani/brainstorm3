classdef BorderFactory
% BORDERFACTORY: Stand-in for javax.swing.BorderFactory when MATLAB runs without Java (web interface).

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
    function jBorder = createEmptyBorder(varargin)
        jBorder = javax.swing.border.Border();
        if (nargin == 4)
            jBorder.Insets = [varargin{:}];
        end
    end
    function jBorder = createTitledBorder(title)
        jBorder = javax.swing.border.Border();
        jBorder.Type  = 'titled';
        jBorder.Title = char(title);
    end
    function jBorder = createLineBorder(color, varargin)
        jBorder = javax.swing.border.Border();
        jBorder.Type   = 'line';
        jBorder.Color  = color;
        jBorder.Insets = [1 1 1 1];
    end
    function jBorder = createMatteBorder(top, left, bottom, right, color)
        jBorder = javax.swing.border.Border();
        jBorder.Type   = 'line';
        jBorder.Color  = color;
        jBorder.Insets = [top left bottom right];
    end
    function jBorder = createBevelBorder(varargin)
        jBorder = javax.swing.border.Border();
        jBorder.Type   = 'line';
        jBorder.Color  = java.awt.Color(.7, .7, .7);
        jBorder.Insets = [1 1 1 1];
    end
    function jBorder = createEtchedBorder(varargin)
        jBorder = javax.swing.BorderFactory.createBevelBorder();
    end
    function jBorder = createCompoundBorder(jBorder, varargin)
    end
end
end
