classdef JFrame < java.awt.Window
% JFRAME: Stand-in for javax.swing.JFrame when MATLAB runs without Java (web interface).
% Window.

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
    Title   = '';
    IsModal = false;
    MenuBar = [];
end
properties (Constant)
    DO_NOTHING_ON_CLOSE = 0;
    HIDE_ON_CLOSE       = 1;
    DISPOSE_ON_CLOSE    = 2;
    EXIT_ON_CLOSE       = 3;
end
methods
    function this = JFrame(varargin)
        this.Visible = false;
        this.Layout  = java.awt.BorderLayout();
        for i = 1:nargin
            if ischar(varargin{i})
                this.Title = varargin{i};
            elseif islogical(varargin{i}) || isnumeric(varargin{i})
                this.IsModal = ~isempty(varargin{i}) && logical(varargin{i});
            end
        end
    end
    function jPanel = getContentPane(this)
        jPanel = this;
    end
    function setTitle(this, value)
        this.Title = char(value);
        this.touch();
    end
    function value = getTitle(this)
        value = this.Title;
    end
    function setModal(this, value)
        this.IsModal = logical(value);
        this.touch();
    end
    function setVisible(this, value)
        this.Visible = logical(value);
        bst_web_panel('Window', this);
    end
    function show(this)
        this.setVisible(true);
    end
    function hide(this)
        this.setVisible(false);
    end
    function dispose(this)
        this.setVisible(false);
        this.fire('WindowClosedCallback');
    end
    function setJMenuBar(this, jMenuBar)
        this.MenuBar    = jMenuBar;
        jMenuBar.Parent = this;
        this.touch(true);
    end
    function jMenuBar = getJMenuBar(this)
        jMenuBar = this.MenuBar;
    end
    function setAlwaysOnTop(this, varargin),           end %#ok<*MANU,*INUSD>
    function setDefaultCloseOperation(this, varargin), end
    function setIconImage(this, varargin),             end
    function setResizable(this, varargin),             end
    function setUndecorated(this, varargin),           end
    function setExtendedState(this, varargin),         end
    function setMaximizedBounds(this, varargin),       end
    function setLocationRelativeTo(this, varargin),    end
    function setFocusableWindowState(this, varargin),  end
    function setAutoRequestFocus(this, varargin),      end
    function toFront(this),                            end
    function toBack(this),                             end
end
end
