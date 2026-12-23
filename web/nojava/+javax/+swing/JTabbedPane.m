classdef JTabbedPane < javax.swing.JComponent
% JTABBEDPANE: Stand-in for javax.swing.JTabbedPane when MATLAB runs without Java (web interface).
% One panel per tab.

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
    Titles   = {};
    Icons    = {};
    Tips     = {};
    Colors   = {};       % Color of the title of each tab: java.awt.Color or []
    TabComps = {};       % Content of the button of each tab: only used by Brainstorm, not displayed
    iCurrent = -1;
    Placement = 1;       % Position of the buttons
end
properties (Constant)
    WRAP_TAB_LAYOUT   = 0;
    SCROLL_TAB_LAYOUT = 1;
end
methods
    function this = JTabbedPane(placement, varargin)
        if (nargin >= 1)
            this.Placement = placement;
        end
    end
    function n = getTabCount(this)
        n = length(this.Titles);
    end
    function i = getSelectedIndex(this)
        i = this.iCurrent;
    end
    function setSelectedIndex(this, i)
        if (this.iCurrent ~= i)
            this.iCurrent = i;
            this.touch();
            this.fire('StateChangedCallback');
        end
    end
    function jComp = getSelectedComponent(this)
        jComp = [];
        if (this.iCurrent >= 0) && (this.iCurrent < length(this.Items))
            jComp = this.Items{this.iCurrent + 1};
        end
    end
    function setSelectedComponent(this, jComp)
        i = this.indexOfComponent(jComp);
        if (i >= 0)
            this.setSelectedIndex(i);
        end
    end
    function i = indexOfComponent(this, jComp)
        i = find(cellfun(@(c)isequal(c, jComp), this.Items), 1) - 1;
        if isempty(i)
            i = -1;
        end
    end
    function i = indexOfTab(this, title)
        i = find(strcmp(this.Titles, char(title)), 1) - 1;
        if isempty(i)
            i = -1;
        end
    end
    function title = getTitleAt(this, i)
        title = this.Titles{i + 1};
    end
    function setTitleAt(this, i, title)
        this.Titles{i + 1} = char(title);
        this.touch();
    end
    function jComp = getComponentAt(this, i)
        jComp = this.Items{i + 1};
    end
    function jComp = add(this, varargin)
        % add(title, jComp), add(jComp, title)
        iItem = find(cellfun(@(c)isa(c, 'javax.swing.JComponent'), varargin), 1);
        jComp = varargin{iItem};
        varargin(iItem) = [];
        title = '';
        if ~isempty(varargin)
            title = varargin{1};
        end
        this.insertTab(title, [], jComp, '', length(this.Titles));
    end
    % addTab(title, jComp), addTab(title, icon, jComp), addTab(title, icon, jComp, tooltip)
    function addTab(this, title, varargin)
        icon  = [];
        jComp = javax.swing.JPanel();
        tip   = '';
        for i = 1:length(varargin)
            if ischar(varargin{i})
                tip = varargin{i};
            elseif isa(varargin{i}, 'javax.swing.ImageIcon')
                icon = varargin{i};
            elseif ~isempty(varargin{i})
                jComp = varargin{i};
            end
        end
        this.insertTab(title, icon, jComp, tip, length(this.Titles));
    end
    function insertTab(this, title, icon, jComp, tip, pos)
        this.insertChild(jComp, pos);
        this.Titles = [this.Titles(1:pos), {char(title)}, this.Titles(pos+1:end)];
        this.Icons  = [this.Icons(1:pos),  {icon},        this.Icons(pos+1:end)];
        this.Tips   = [this.Tips(1:pos),   {char(tip)},   this.Tips(pos+1:end)];
        this.Colors = [this.Colors(1:pos), {[]},          this.Colors(pos+1:end)];
        this.TabComps = [this.TabComps(1:pos), {[]}, this.TabComps(pos+1:end)];
        if (this.iCurrent < 0)
            this.setSelectedIndex(0);
        elseif (this.iCurrent >= pos)
            this.iCurrent = this.iCurrent + 1;
        end
    end
    function removeTabAt(this, i)
        this.removeChild(i);
        this.Titles(i+1) = [];
        this.Icons(i+1)  = [];
        this.Tips(i+1)   = [];
        this.Colors(i+1) = [];
        this.TabComps(i+1) = [];
        iNew = this.iCurrent;
        if (iNew > i)
            iNew = iNew - 1;
        end
        iNew = min(iNew, length(this.Titles) - 1);
        if (iNew ~= this.iCurrent) || (iNew == i)
            this.iCurrent = iNew;
            this.fire('StateChangedCallback');
        end
        this.touch(true);
    end
    function remove(this, item)
        if ~isnumeric(item)
            item = this.indexOfComponent(item);
        end
        if (item >= 0)
            this.removeTabAt(item);
        end
    end
    function removeAll(this)
        removeAll@javax.swing.JComponent(this);
        this.Titles   = {};
        this.Icons    = {};
        this.Tips     = {};
        this.Colors   = {};
        this.TabComps = {};
        this.iCurrent = -1;
    end
    function jComp = getTabComponentAt(this, i)
        jComp = this.TabComps{i + 1};
    end
    function setTabComponentAt(this, i, jComp)
        this.TabComps{i + 1} = jComp;
    end
    function setTabPlacement(this, value)
        this.Placement = value;
        this.touch();
    end
    function setForegroundAt(this, i, jColor)
        this.Colors{i + 1} = jColor;
        this.touch();
    end
    function setTabLayoutPolicy(this, varargin),  end %#ok<*MANU,*INUSD>
end
end
