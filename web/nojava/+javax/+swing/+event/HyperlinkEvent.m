classdef HyperlinkEvent < java.awt.event.ActionEvent
% HYPERLINKEVENT: Same as javax.swing.event.HyperlinkEvent when MATLAB runs without Java (web interface).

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
    Url = '';
end
methods
    function this = HyperlinkEvent(source, url)
        this@java.awt.event.ActionEvent(source, struct('Button', 1));
        this.Url = url;
    end
    function value = getEventType(this) %#ok<MANU>
        value = javax.swing.event.HyperlinkEventType();
    end
    function value = getURL(this)
        value = this.Url;
    end
    function value = getDescription(this)
        value = this.Url;
    end
end
end
