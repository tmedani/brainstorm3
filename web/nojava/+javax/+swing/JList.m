classdef JList < javax.swing.JComponent
% JLIST: Stand-in for javax.swing.JList when MATLAB runs without Java (web interface).
% List with any number of elements selected.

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

properties (Constant)
    % Not the values of Java: here, VERTICAL is the constant of JComponent
    VERTICAL_WRAP   = 11;
    HORIZONTAL_WRAP = 12;
end
properties
    Model         = [];     % javax.swing.DefaultListModel
    iSelected     = [];     % Indices of the selected elements, first = 0
    SelectionMode = 2;
    Orientation   = 1;
    RowCount      = 0;
    Renderer      = [];
    Reveal        = -1;     % The browser scrolls to this element
    IsMoving      = false;
end
methods
    function this = JList(varargin)
        this.Model = javax.swing.DefaultListModel();
        this.Model.Owner = this;
        if (nargin >= 1)
            if isa(varargin{1}, 'javax.swing.DefaultListModel')
                this.setModel(varargin{1});
            else
                this.setListData(varargin{1});
            end
        end
    end
    function setListData(this, values)
        % Also an array of objects, for example [BstListItem(...), BstListItem(...)]
        if ~iscell(values)
            values = num2cell(values);
        end
        this.Model.Values = values(:)';
        this.iSelected = [];
        this.touch();
    end
    function setModel(this, model)
        this.Model  = model;
        model.Owner = this;
        isSelected  = ~isempty(this.iSelected);
        this.iSelected = [];
        this.touch();
        if isSelected
            this.fire('ValueChangedCallback');
        end
    end
    function model = getModel(this)
        model = this.Model;
    end
    function listChanged(this)
        this.iSelected(this.iSelected >= length(this.Model.Values)) = [];
        this.touch();
    end
    % Same as in Java: the selection stays on the same elements when others are added or removed before them
    function elementAdded(this, i)
        isAfter = (this.iSelected >= i);
        this.iSelected(isAfter) = this.iSelected(isAfter) + 1;
        this.selectionMoved(any(isAfter));
    end
    function elementRemoved(this, i)
        isRemoved = (this.iSelected == i);
        isAfter   = (this.iSelected > i);
        this.iSelected(isAfter)   = this.iSelected(isAfter) - 1;
        this.iSelected(isRemoved) = [];
        this.selectionMoved(any(isRemoved) || any(isAfter));
    end
    function selectionMoved(this, isMoved)
        this.touch();
        if isMoved
            this.fire('ValueChangedCallback');
        end
    end
    function i = getSelectedIndex(this)
        i = min(this.iSelected);
        if isempty(i)
            i = -1;
        end
    end
    function i = getSelectedIndices(this)
        i = sort(this.iSelected(:));
    end
    function setSelectedIndex(this, i)
        this.setSelectedIndices(i);
    end
    function setSelectedIndices(this, i)
        i = unique(double(i(:)'));
        i = i((i >= 0) & (i < length(this.Model.Values)));
        if ~isequal(i, sort(this.iSelected(:)'))
            this.iSelected = i;
            this.touch();
            this.fire('ValueChangedCallback');
        end
    end
    function setSelectionInterval(this, i1, i2)
        this.setSelectedIndices(min(i1, i2):max(i1, i2));
    end
    function addSelectionInterval(this, i1, i2)
        this.setSelectedIndices([this.iSelected(:)', i1:i2]);
    end
    function removeSelectionInterval(this, i1, i2)
        this.setSelectedIndices(setdiff(this.iSelected(:)', i1:i2));
    end
    function clearSelection(this)
        this.setSelectedIndices([]);
    end
    function value = isSelectionEmpty(this)
        value = isempty(this.iSelected);
    end
    function item = getSelectedValue(this)
        item = [];
        if ~isempty(this.iSelected)
            item = this.Model.Values{min(this.iSelected) + 1};
        end
    end
    function items = getSelectedValues(this)
        items = this.Model.Values(sort(this.iSelected(:)') + 1)';
        if ~isempty(items) && ~any(cellfun(@ischar, items))
            items = [items{:}]';
        end
    end
    function setSelectedValue(this, item, varargin)
        i = find(cellfun(@(c)isequal(c, item) || strcmp(char(c), char(item)), this.Model.Values), 1);
        if ~isempty(i)
            this.setSelectedIndices(i - 1);
        end
    end
    function setSelectionMode(this, value)
        this.SelectionMode = value;
        this.touch();
    end
    function setLayoutOrientation(this, value)
        this.Orientation = value;
        this.touch();
    end
    function setVisibleRowCount(this, value)
        this.RowCount = value;
        this.touch();
    end
    function setCellRenderer(this, value)
        this.Renderer = value;
        this.touch();
    end
    function value = getCellRenderer(this)
        value = this.Renderer;
    end
    function model = getSelectionModel(this) %#ok<MANU>
        model = javax.swing.ListSelectionModel();
    end
    function rect = getCellBounds(this, i, varargin) %#ok<INUSL>
        % Not known here: only used for the scroll
        rect = java.awt.Rectangle(0, i, 100, 1);
    end
    function scrollRectToVisible(this, rect)
        if ~isempty(rect)
            this.ensureIndexIsVisible(rect.y);
        end
    end
    function ensureIndexIsVisible(this, i)
        this.Reveal = double(i);
        this.touch();
    end
    function i = locationToIndex(this, point) %#ok<INUSD>
        i = bst_web_panel('MouseIndex');
    end
    function value = getValueIsAdjusting(this)
        value = this.IsMoving;
    end
    function setFixedCellHeight(this, varargin), end %#ok<*MANU,*INUSD>
    function setFixedCellWidth(this, varargin),  end
end
end
