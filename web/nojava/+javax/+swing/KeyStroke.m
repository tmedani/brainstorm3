classdef KeyStroke
% KEYSTROKE: Name of javax.swing.KeyStroke when MATLAB runs without Java (web interface).
%
% Empty class. It exists only because a MATLAB file that contains "import javax.swing.KeyStroke"
% cannot be read at all if the name is unknown.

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
    % {keyCode, modifiers}, see bst_web_menu.m
    function jKey = getKeyStroke(keyCode, modifiers)
        if (nargin < 2)
            modifiers = 0;
        end
        jKey = {keyCode, modifiers};
    end
end
end
