classdef JScrollPane < javax.swing.JComponent
% JSCROLLPANE: Stand-in for javax.swing.JScrollPane when MATLAB runs without Java (web interface).
% Panel with scroll bars.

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
    HPolicy = 30;
    VPolicy = 20;
end
methods
    function this = JScrollPane(jComp)
        if (nargin >= 1) && ~isempty(jComp)
            this.setViewportView(jComp);
        end
    end
    function setViewportView(this, jComp)
        this.removeAll();
        this.add(jComp);
    end
    % jScroll.getLayout.getViewport.setView(jComp)
    function this = getLayout(this)
    end
    function this = getViewport(this)
    end
    function setView(this, jComp)
        this.setViewportView(jComp);
    end
    function jComp = getView(this)
        jComp = this.Items{1};
    end
    function setHorizontalScrollBarPolicy(this, value)
        this.HPolicy = value;
        this.touch();
    end
    function setVerticalScrollBarPolicy(this, value)
        this.VPolicy = value;
        this.touch();
    end
    function jBar = getVerticalScrollBar(this) %#ok<MANU>
        jBar = javax.swing.JScrollBar();
    end
    function jBar = getHorizontalScrollBar(this)
        jBar = this.getVerticalScrollBar();
    end
end
properties (Constant)
    VERTICAL_SCROLLBAR_AS_NEEDED   = 20;
    VERTICAL_SCROLLBAR_NEVER       = 21;
    VERTICAL_SCROLLBAR_ALWAYS      = 22;
    HORIZONTAL_SCROLLBAR_AS_NEEDED = 30;
    HORIZONTAL_SCROLLBAR_NEVER     = 31;
    HORIZONTAL_SCROLLBAR_ALWAYS    = 32;
end
end
