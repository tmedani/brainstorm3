classdef UIManager
% UIMANAGER: Colors of the interface, replaces the Java class in the web interface.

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
    function jColor = getColor(name)
        switch (name)
            case {'Panel.background', 'Button.background', 'ToggleButton.background'}
                jColor = java.awt.Color(.94, .94, .94);
            case {'Button.select', 'ToggleButton.select'}
                jColor = java.awt.Color(.72, .81, .9);
            otherwise
                jColor = [];
        end
    end
    function put(varargin)
    end
end
end
