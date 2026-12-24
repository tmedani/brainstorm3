classdef JComboBox < javax.swing.JComponent
% JCOMBOBOX: Stand-in for javax.swing.JComboBox when MATLAB runs without Java (web interface).
% List with one element selected.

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
    Values   = {};          % Text or org.brainstorm.list.BstListItem
    iCurrent = -1;
    Editable = false;
    Edited   = [];          % Text written by the user, [] if it is an element of the list
    Renderer = [];
end
methods
    function this = JComboBox(varargin)
        if (nargin >= 1)
            this.setValues(varargin{1});
        end
    end
    function setValues(this, values)
        if isa(values, 'javax.swing.DefaultComboBoxModel')
            values = values.Values;
        else
            values = javax.swing.DefaultComboBoxModel(values).Values;
        end
        this.Values   = values;
        this.iCurrent = -1 + ~isempty(values);
        this.Edited   = [];
        this.touch();
    end
    function setModel(this, model)
        this.setValues(model);
    end
    function model = getModel(this)
        model = this;
    end
    function n = getSize(this)
        n = length(this.Values);
    end
    function item = getElementAt(this, i)
        % Outside of the list: null, as in Java
        item = [];
        if (i >= 0) && (i < length(this.Values))
            item = this.Values{i + 1};
        end
    end
    function addItem(this, item)
        this.Values{end+1} = item;
        this.touch();
        % The first element is selected
        if (this.iCurrent < 0)
            this.setSelectedIndex(0);
        end
    end
    function insertItemAt(this, item, i)
        this.Values = [this.Values(1:i), {item}, this.Values(i+1:end)];
        if (this.iCurrent >= i)
            this.iCurrent = this.iCurrent + 1;
        end
        this.touch();
    end
    function removeAllItems(this)
        this.Values   = {};
        this.iCurrent = -1;
        this.Edited   = [];
        this.touch();
    end
    function n = getItemCount(this)
        n = length(this.Values);
    end
    function item = getItemAt(this, i)
        item = this.getElementAt(i);
    end
    function i = getSelectedIndex(this)
        i = this.iCurrent;
        if ischar(this.Edited)
            i = -1;
        end
    end
    function setSelectedIndex(this, i)
        i = double(i);
        if (i >= length(this.Values))
            error('BstWeb:InvalidIndex', 'setSelectedIndex: %d out of bounds', i);
        end
        isChanged = (i ~= this.iCurrent) || ischar(this.Edited);
        this.iCurrent = i;
        this.Edited   = [];
        if isChanged
            this.touch();
            this.fire('ItemStateChangedCallback');
        end
        this.fire('ActionPerformedCallback');
    end
    function item = getSelectedItem(this)
        if ischar(this.Edited)
            item = this.Edited;
        elseif (this.iCurrent < 0)
            item = [];
        else
            item = this.Values{this.iCurrent + 1};
        end
    end
    function list = getSelectedObjects(this)
        list = {this.getSelectedItem()};
    end
    function setSelectedItem(this, item)
        if ischar(item)
            i = find(cellfun(@(c)strcmp(char(c), item), this.Values), 1);
        else
            i = find(cellfun(@(c)isequal(c, item), this.Values), 1);
        end
        if ~isempty(i)
            this.setSelectedIndex(i - 1);
        elseif this.Editable
            % Text that is not in the list: the panel receives it as any other element
            item = char(item);
            isChanged = ~ischar(this.Edited) || ~strcmp(this.Edited, item);
            this.Edited = item;
            if isChanged
                this.touch();
                this.fire('ItemStateChangedCallback');
            end
            this.fire('ActionPerformedCallback');
        end
    end
    function setEditable(this, value)
        this.Editable = logical(value);
        this.touch();
    end
    function setRenderer(this, value)
        this.Renderer = value;
    end
    function setMaximumRowCount(this, varargin), end %#ok<*MANU,*INUSD>
end
end
