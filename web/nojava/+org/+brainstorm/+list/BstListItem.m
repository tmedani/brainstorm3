classdef BstListItem < handle
% BSTLISTITEM: Stand-in for org.brainstorm.list.BstListItem when MATLAB runs without Java (web interface).
% Element of a list.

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
    Type      = '';
    Comment   = '';
    Text      = '';
    UserData  = [];
    RGB       = [];
end
methods
    function this = BstListItem(itemType, comment, text, userData, r, g, b)
        if (nargin >= 3)
            this.Type    = char(itemType);
            this.Comment = char(comment);
            this.Text    = char(text);
        end
        if (nargin >= 4)
            this.UserData = userData;
        end
        if (nargin >= 7)
            this.RGB = double([r g b]);
        end
    end
    function value = getType(this)
        value = this.Type;
    end
    function value = getName(this)
        value = this.Text;
    end
    function setName(this, value)
        this.Text = char(value);
    end
    function value = getComment(this)
        value = this.Comment;
    end
    % Second argument of the constructor: called "fileName" in the Java class
    function value = getFileName(this)
        value = this.Comment;
    end
    function value = getUserData(this)
        value = this.UserData;
    end
    function setUserData(this, value)
        this.UserData = value;
    end
    function value = getColor(this)
        value = java.awt.Color(this.RGB);
    end
    % setColor(java.awt.Color), or setColor(r, g, b)
    function setColor(this, r, g, b)
        if (nargin < 4)
            this.RGB = double(r.RGB(1:3));
        else
            this.RGB = double([r g b]);
        end
    end
    function value = toString(this)
        value = this.Text;
    end
    function value = char(this)
        value = this.Text;
    end
end
end
