classdef JTable < javax.swing.JComponent
% JTABLE: Stand-in for javax.swing.JTable when MATLAB runs without Java (web interface).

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
    Model     = [];         % javax.swing.table.DefaultTableModel
    Columns   = {};         % javax.swing.table.TableColumn
    iSelected = [];         % Lines selected, first = 0
    Selection = [];         % javax.swing.ListSelectionModel
    Reveal    = -1;
    Cell      = [];         % Label with the text of a cell, to get its size
end
properties (Constant)
    AUTO_RESIZE_OFF                = 0;
    AUTO_RESIZE_NEXT_COLUMN        = 1;
    AUTO_RESIZE_SUBSEQUENT_COLUMNS = 2;
    AUTO_RESIZE_LAST_COLUMN        = 3;
    AUTO_RESIZE_ALL_COLUMNS        = 4;
end
methods
    function this = JTable(varargin)
        this.Selection = javax.swing.ListSelectionModel();
        this.Selection.Owner = this;
        if (nargin == 1)
            this.setModel(varargin{1});
        elseif (nargin == 2) && iscell(varargin{1})
            model = javax.swing.table.DefaultTableModel(varargin{2}, 0);
            model.Data = varargin{1};
            this.setModel(model);
        else
            this.setModel(javax.swing.table.DefaultTableModel(0, 0));
        end
    end
    function setModel(this, model)
        this.Model  = model;
        model.Owner = this;
        this.Columns = cell(1, model.getColumnCount());
        for i = 1:length(this.Columns)
            this.Columns{i} = javax.swing.table.TableColumn(this, model.getColumnName(i - 1));
        end
        this.iSelected = [];
        this.touch();
    end
    function model = getModel(this)
        model = this.Model;
    end
    function n = getRowCount(this)
        n = this.Model.getRowCount();
    end
    function n = getColumnCount(this)
        n = this.Model.getColumnCount();
    end
    function value = getValueAt(this, iRow, iCol)
        value = this.Model.getValueAt(iRow, iCol);
    end
    function setValueAt(this, value, iRow, iCol)
        this.Model.setValueAt(value, iRow, iCol);
    end
    % jTable.getColumnModel().getColumn(i)
    function this = getColumnModel(this)
    end
    function jColumn = getColumn(this, i)
        jColumn = this.Columns{i + 1};
    end
    function model = getSelectionModel(this)
        model = this.Selection;
    end
    function i = getSelectedRows(this)
        i = sort(this.iSelected(:));
    end
    function i = getSelectedRow(this)
        i = min(this.iSelected);
        if isempty(i)
            i = -1;
        end
    end
    function setSelectedRows(this, i)
        this.iSelected = unique(double(i(:)'));
        this.touch();
        if isfield(this.Selection.Callbacks, 'ValueChangedCallback') && ~isempty(this.Selection.Callbacks.ValueChangedCallback)
            bst_web_panel('Fire', this.Selection, 'ValueChangedCallback');
        end
    end
    function setRowSelectionInterval(this, i1, i2)
        this.setSelectedRows(i1:i2);
    end
    function clearSelection(this)
        this.setSelectedRows([]);
    end
    function jHeader = getTableHeader(this)
        jHeader = this;
    end
    function jRenderer = getDefaultRenderer(this, varargin)
        jRenderer = this;
    end
    function jRenderer = getCellRenderer(this, varargin)
        jRenderer = this;
    end
    function jLabel = getTableCellRendererComponent(this, jTable, value, varargin) %#ok<INUSL>
        if isempty(this.Cell)
            this.Cell = javax.swing.JLabel();
        end
        if isnumeric(value) || islogical(value)
            value = num2str(value);
        end
        this.Cell.Text = char(value);
        jLabel = this.Cell;
    end
    function value = isEditing(this) %#ok<MANU>
        value = false;
    end
    function jEditor = getCellEditor(this)
        jEditor = this;
    end
    function rect = getCellRect(this, iRow, varargin) %#ok<INUSL>
        rect = java.awt.Rectangle(0, iRow, 100, 1);
    end
    function scrollRectToVisible(this, rect)
        this.Reveal = double(rect.y);
        this.touch();
    end
    function i = rowAtPoint(this, varargin) %#ok<INUSD>
        i = bst_web_panel('MouseIndex');
    end
    function setReorderingAllowed(this, varargin),    end %#ok<*MANU,*INUSD>
    function setRowHeight(this, varargin),            end
    function setSelectionMode(this, varargin),        end
    function setSelectionBackground(this, varargin),  end
    function setSelectionForeground(this, varargin),  end
    function setAutoResizeMode(this, varargin),       end
    function setPreferredScrollableViewportSize(this, varargin), end
    function setShowGrid(this, varargin),             end
    function setGridColor(this, varargin),            end
    function setAutoCreateRowSorter(this, varargin),  end
    function setRowSelectionAllowed(this, varargin),  end
    function setColumnSelectionAllowed(this, varargin), end
    function setCellSelectionEnabled(this, varargin), end
    function setFillsViewportHeight(this, varargin),  end
    function stopCellEditing(this),                   end
end
end
