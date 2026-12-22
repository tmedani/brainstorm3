classdef JComponent < handle
% JCOMPONENT: Stand-in for javax.swing.JComponent when MATLAB runs without Java (web interface).
%
% Nothing is displayed: the object only remembers the text, the icon, the state, the children and the
% callbacks. The menus built by the existing Brainstorm functions are then sent to the browser.
% See bst_web_menu.m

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
    Items     = {};         % Children (menu items, separators, panels...)
    Parent    = [];         % Component that contains this one
    Text      = '';
    Icon      = [];
    ToolTip   = '';
    Enabled   = true;
    Visible   = true;
    Selected  = false;
    Color     = [];         % Text color: javax.swing Color or []
    Callbacks = struct();   % One field per callback, see java_setcb.m
end
properties (Dependent)
    class                   % Java syntax: jItem.class
end

methods
    function value = get.class(this)
        value = builtin('class', this);
    end

    % ===== CHILDREN =====
    function jItem = add(this, varargin)
        % add(jItem), add(jItem, constrain), add(constrain, jItem)
        iItem = find(cellfun(@(c)isa(c, 'javax.swing.JComponent'), varargin), 1);
        jItem = varargin{iItem};
        jItem.Parent = this;
        this.Items{end+1} = jItem;
    end
    function addSeparator(this, varargin)
        this.add(javax.swing.JSeparator());
    end
    function jItem = insert(this, jItem, pos)
        jItem.Parent = this;
        this.Items = [this.Items(1:pos), {jItem}, this.Items(pos+1:end)];
    end
    function insertSeparator(this, pos)
        this.insert(javax.swing.JSeparator(), pos);
    end
    function remove(this, item)
        if isnumeric(item)
            this.Items(item + 1) = [];
        else
            this.Items(cellfun(@(c)isequal(c, item), this.Items)) = [];
        end
    end
    function removeAll(this)
        this.Items = {};
    end
    function n = getComponentCount(this)
        n = length(this.Items);
    end
    function n = getMenuComponentCount(this)
        n = length(this.Items);
    end
    function n = getItemCount(this)
        n = length(this.Items);
    end
    function jItem = getComponent(this, i)
        jItem = this.Items{i + 1};
    end
    function jItem = getMenuComponent(this, i)
        jItem = this.Items{i + 1};
    end
    function jItem = getItem(this, i)
        jItem = this.Items{i + 1};
    end
    function jParent = getParent(this)
        jParent = this.Parent;
        % With Java, the parent of a menu always exists
        if isempty(jParent)
            jParent = this;
        end
    end

    % ===== PROPERTIES =====
    function setText(this, value)
        this.Text = char(value);
    end
    function value = getText(this)
        value = this.Text;
    end
    function setIcon(this, value)
        this.Icon = value;
    end
    function value = getIcon(this)
        value = this.Icon;
    end
    function setToolTipText(this, value)
        this.ToolTip = char(value);
    end
    function setEnabled(this, value)
        this.Enabled = logical(value);
    end
    function value = isEnabled(this)
        value = this.Enabled;
    end
    function setVisible(this, value)
        this.Visible = logical(value);
    end
    function value = isVisible(this)
        value = this.Visible;
    end
    function setSelected(this, value)
        this.Selected = logical(value);
    end
    function value = isSelected(this)
        value = this.Selected;
    end
    function setForeground(this, value)
        this.Color = value;
    end

    % ===== DISPLAY ONLY: NOTHING TO DO =====
    function setFont(this, varargin),                end %#ok<*MANU,*INUSD>
    function setMargin(this, varargin),              end
    function setBorder(this, varargin),              end
    function setLayout(this, varargin),              end
    function setOpaque(this, varargin),              end
    function setBackground(this, varargin),          end
    function setFocusable(this, varargin),           end
    function setPreferredSize(this, varargin),       end
    function setMinimumSize(this, varargin),         end
    function setMaximumSize(this, varargin),         end
    function setHorizontalAlignment(this, varargin), end
    function pack(this),                             end
    function invalidate(this),                       end
    function repaint(this),                          end
end
end
