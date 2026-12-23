classdef JComponent < matlab.mixin.Heterogeneous & handle
% JCOMPONENT: Stand-in for javax.swing.JComponent when MATLAB runs without Java (web interface).
% Nothing is displayed here: the object only remembers its properties, its children and its callbacks.
% The menus (bst_web_menu.m) and the panels (bst_web_panel.m) are then sent to the browser.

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
    Items       = {};         % Children (menu items, separators, panels...)
    Constraints = {};         % Position of each child in the layout of the panel
    Parent      = [];         % Component that contains this one
    Text        = '';
    Icon        = [];
    ToolTip     = '';
    Enabled     = true;
    Visible     = true;
    Selected    = false;
    Color       = [];         % Text color: java.awt.Color or []
    Background  = [];
    Opaque      = true;
    Font        = [];
    Border      = [];
    Layout      = [];
    HAlign      = [];
    Size        = [];         % Preferred size: java.awt.Dimension or []
    MaxSize     = [];
    MinSize     = [];
    Popup       = [];
    Name        = '';
    Callbacks   = struct();   % One field per callback, see java_setcb.m
    WebId       = 0;          % Identifier in the browser, 0 if it is not displayed
    WebChanged  = false;      % The browser does not have the last version
    WebChildren = false;      % Same for the list of children
end
properties (Dependent)
    class                     % Java syntax: jItem.class
end
properties (Constant)
    LEFT     = 2;
    RIGHT    = 4;
    CENTER   = 0;
    TOP      = 1;
    BOTTOM   = 3;
    LEADING  = 10;
    TRAILING = 11;
    LEFT_ALIGNMENT   = 0;
    CENTER_ALIGNMENT = .5;
    RIGHT_ALIGNMENT  = 1;
    TOP_ALIGNMENT    = 0;
    BOTTOM_ALIGNMENT = 1;
    HORIZONTAL = 0;
    VERTICAL   = 1;
end

methods
    function value = get.class(this)
        value = builtin('class', this);
    end

    % ===== CHANGES =====
    % The browser does not have the last version of this component
    function touch(this, isChildren)
        if (this.WebId == 0)
            return;
        end
        if (nargin >= 2) && isChildren
            this.WebChildren = true;
        end
        if ~this.WebChanged
            this.WebChanged = true;
            bst_web_panel('Dirty', this);
        end
    end
    % With Java, some functions also run the callback
    function fire(this, callbackName, varargin)
        if isfield(this.Callbacks, callbackName) && ~isempty(this.Callbacks.(callbackName))
            bst_web_panel('Fire', this, callbackName, varargin{:});
        end
    end

    % ===== CHILDREN =====
    function varargout = add(this, varargin)
        % add(jItem), add(jItem, constrain), add(constrain, jItem), add(title, jItem), add(jItem, index)
        iItem = find(cellfun(@(c)isa(c, 'javax.swing.JComponent'), varargin), 1);
        jItem = varargin{iItem};
        varargin(iItem) = [];
        if isempty(varargin)
            constraint = [];
        else
            constraint = varargin{1};
        end
        % Already in a panel (maybe this one): moved
        if ~isempty(jItem.Parent) && isvalid(jItem.Parent)
            jItem.Parent.remove(jItem);
        end
        if isnumeric(constraint) && isscalar(constraint) && (constraint >= 0) && (constraint < length(this.Items))
            % add(jItem, index)
            this.insertChild(jItem, double(constraint));
        else
            if isnumeric(constraint)
                constraint = [];
            end
            jItem.Parent = this;
            this.Items{end+1}       = jItem;
            this.Constraints{length(this.Items)} = constraint;
            this.touch(true);
        end
        if (nargout >= 1)
            varargout{1} = jItem;
        end
    end
    function addSeparator(this, varargin)
        this.add(javax.swing.JSeparator());
    end
    function jItem = insert(this, jItem, pos)
        this.insertChild(jItem, pos);
    end
    function insertChild(this, jItem, pos)
        this.Constraints{length(this.Items) + 1} = [];
        this.Constraints = [this.Constraints(1:pos), {[]}, this.Constraints(pos+1:end-1)];
        this.Items = [this.Items(1:pos), {jItem}, this.Items(pos+1:end)];
        jItem.Parent = this;
        this.touch(true);
    end
    function insertSeparator(this, pos)
        this.insert(javax.swing.JSeparator(), pos);
    end
    function remove(this, item)
        this.removeChild(item);
    end
    function removeChild(this, item)
        this.Constraints{length(this.Items) + 1} = [];
        this.Constraints(end) = [];
        if isnumeric(item)
            iItem = item + 1;
        else
            iItem = find(cellfun(@(c)(c == item), this.Items));
        end
        for i = iItem(:)'
            this.Items{i}.Parent = [];
        end
        this.Items(iItem)       = [];
        this.Constraints(iItem) = [];
        this.touch(true);
    end
    function removeAll(this)
        this.Items       = {};
        this.Constraints = {};
        this.touch(true);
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
    function list = getSubElements(this)
        list = this.getComponents();
    end
    function list = getComponents(this)
        list = [this.Items{:}];
    end
    function jParent = getParent(this)
        jParent = this.Parent;
        % With Java, the parent of a menu always exists
        if isempty(jParent)
            jParent = this;
        end
    end
    function jTop = getTopLevelAncestor(this)
        jTop = this;
        while ~isempty(jTop.Parent) && isvalid(jTop.Parent)
            jTop = jTop.Parent;
        end
        if ~isa(jTop, 'javax.swing.JFrame')
            jTop = [];
        end
    end
    function jPane = getRootPane(this)
        jPane = this.getTopLevelAncestor();
    end

    % ===== PROPERTIES =====
    function setText(this, value)
        value = char(value);
        if ~strcmp(this.Text, value)
            this.Text = value;
            this.touch();
        end
    end
    function value = getText(this)
        value = this.Text;
    end
    function setIcon(this, value)
        this.Icon = value;
        this.touch();
    end
    function value = getIcon(this)
        value = this.Icon;
    end
    function setToolTipText(this, value)
        value = char(value);
        if ~strcmp(this.ToolTip, value)
            this.ToolTip = value;
            this.touch();
        end
    end
    function setEnabled(this, value)
        value = logical(value);
        if (this.Enabled ~= value)
            this.Enabled = value;
            this.touch();
        end
    end
    function value = isEnabled(this)
        value = this.Enabled;
    end
    function setVisible(this, value)
        value = logical(value);
        if (this.Visible ~= value)
            this.Visible = value;
            this.touch();
        end
    end
    function value = isVisible(this)
        value = this.Visible;
    end
    function value = isShowing(this)
        value = this.Visible;
    end
    function setSelected(this, value)
        value = logical(value);
        if (this.Selected ~= value)
            this.Selected = value;
            this.touch();
            this.fire('ItemStateChangedCallback');
            this.fire('StateChangedCallback');
        end
    end
    function value = isSelected(this)
        value = this.Selected;
    end
    function setForeground(this, value)
        this.Color = value;
        this.touch();
    end
    function value = getForeground(this)
        value = this.Color;
    end
    function setBackground(this, value)
        this.Background = value;
        this.touch();
    end
    function value = getBackground(this)
        value = this.Background;
        if isempty(value)
            value = java.awt.Color(.94, .94, .94);
        end
    end
    function setOpaque(this, value)
        this.Opaque = logical(value);
        this.touch();
    end
    function setFont(this, value)
        this.Font = value;
        this.touch();
    end
    function value = getFont(this)
        value = this.Font;
        if isempty(value)
            value = java.awt.Font();
        end
    end
    function setBorder(this, value)
        this.Border = value;
        if ~isempty(value) && isa(value, 'javax.swing.border.Border')
            value.Owner = this;
        end
        this.touch();
    end
    function value = getBorder(this)
        value = this.Border;
    end
    function setLayout(this, value)
        this.Layout = value;
        if isa(value, 'java.awt.GridBagLayout')
            value.Owner = this;
        end
        this.touch();
    end
    function value = getLayout(this)
        value = this.Layout;
    end
    function setHorizontalAlignment(this, value)
        this.HAlign = value;
        this.touch();
    end
    function setPreferredSize(this, value)
        this.Size = value;
        this.touch();
    end
    % get(jComponent, 'Border'), get(jComponent, 'StateChangedCallback')
    function value = get(this, name)
        value = bst_web_javaprop(this, name);
    end
    function value = getPreferredSize(this)
        value = this.Size;
        if isempty(value)
            value = java.awt.Dimension(100, 20);
        end
    end
    function setMinimumSize(this, value)
        this.MinSize = value;
        this.touch();
    end
    function setMaximumSize(this, value)
        this.MaxSize = value;
        this.touch();
    end
    function value = getMaximumSize(this)
        value = this.MaxSize;
        if isempty(value)
            value = java.awt.Dimension(32767, 32767);
        end
    end
    function setName(this, value)
        this.Name = char(value);
    end
    function value = getName(this)
        value = this.Name;
    end
    function setComponentPopupMenu(this, value)
        this.Popup = value;
    end
    function value = getComponentPopupMenu(this)
        value = this.Popup;
    end

    % ===== POSITION ON THE SCREEN: NOT KNOWN =====
    function value = getHeight(this)
        value = this.getPreferredSize().getHeight();
    end
    function value = getWidth(this)
        value = this.getPreferredSize().getWidth();
    end
    function value = getSize(this)
        value = this.getPreferredSize();
    end
    function value = getX(this)
        value = 0;
    end
    function value = getY(this)
        value = 0;
    end
    function value = getLocation(this)
        value = java.awt.Point(0, 0);
    end
    function value = getLocationOnScreen(this)
        value = java.awt.Point(0, 0);
    end
    function value = getBounds(this)
        value = java.awt.Rectangle(0, 0, this.getWidth(), this.getHeight());
    end
    function value = hasFocus(this)
        value = bst_web_panel('HasFocus', this);
    end

    % ===== DISPLAY ONLY: NOTHING TO DO =====
    function setMargin(this, varargin),              end %#ok<*MANU,*INUSD>
    function setFocusable(this, varargin),           end
    function setFocusPainted(this, varargin),        end
    function setContentAreaFilled(this, varargin),   end
    function setBorderPainted(this, varargin),       end
    function setRolloverEnabled(this, varargin),     end
    function setVerticalAlignment(this, varargin),   end
    function setAlignmentX(this, varargin),          end
    function setAlignmentY(this, varargin),          end
    function setCursor(this, varargin),              end
    function setTransferHandler(this, varargin),     end
    function setDragEnabled(this, varargin),         end
    function setBounds(this, varargin),              end
    function setSize(this, varargin),                end
    function setLocation(this, varargin),            end
    function setIconTextGap(this, varargin),         end
    function setDoubleBuffered(this, varargin),      end
    function grabFocus(this),                        end
    function requestFocus(this),                     end
    function requestFocusInWindow(this),             end
    function pack(this),                             end
    function invalidate(this),                       end
    function validate(this),                         end
    function revalidate(this),                       end
    function doLayout(this),                         end
    function updateUI(this),                         end
    function repaint(this, varargin)
        this.touch();
    end
end
end
