classdef DefaultTableModel < handle
% DEFAULTTABLEMODEL: Stand-in for javax.swing.table.DefaultTableModel when MATLAB runs without Java (web interface).
% Content of a table.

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
    Data       = {};        % Cell array, one line per row
    Titles     = {};
    IsEditable = [];        % For each column, [] = all the columns can be modified
    Callbacks  = struct();
    Owner      = [];        % javax.swing.JTable
end
methods
    function this = DefaultTableModel(varargin)
        % DefaultTableModel(nRows, nCols), DefaultTableModel(titles, nRows)
        if (nargin == 2)
            if iscell(varargin{1})
                this.Titles = varargin{1}(:)';
                this.Data   = cell(varargin{2}, length(this.Titles));
            else
                this.Data   = cell(varargin{1}, varargin{2});
                this.Titles = arrayfun(@(i)char('A' + mod(i, 26)), 0:varargin{2}-1, 'UniformOutput', 0);
            end
        end
    end
    function changed(this, iRow, iCol)
        if ~isempty(this.Owner)
            this.Owner.touch();
        end
        if isfield(this.Callbacks, 'TableChangedCallback') && ~isempty(this.Callbacks.TableChangedCallback)
            bst_web_panel('Fire', this, 'TableChangedCallback', struct('FirstRow', iRow, 'LastRow', iRow, 'Column', iCol));
        end
    end
    function n = getRowCount(this)
        n = size(this.Data, 1);
    end
    function n = getColumnCount(this)
        n = length(this.Titles);
    end
    function title = getColumnName(this, i)
        title = this.Titles{i + 1};
    end
    function value = getValueAt(this, iRow, iCol)
        value = this.Data{iRow + 1, iCol + 1};
    end
    function setValueAt(this, value, iRow, iCol)
        this.Data{iRow + 1, iCol + 1} = value;
        this.changed(iRow, iCol);
    end
    function addRow(this, values)
        if ~iscell(values)
            values = num2cell(values);
        end
        this.Data(end+1, :) = values(:)';
        this.changed(size(this.Data, 1) - 1, -1);
    end
    function removeRow(this, iRow)
        this.Data(iRow + 1, :) = [];
        this.changed(iRow, -1);
    end
    function insertRow(this, iRow, values)
        this.Data = [this.Data(1:iRow,:); reshape(values, 1, []); this.Data(iRow+1:end,:)];
        this.changed(iRow, -1);
    end
    function setRowCount(this, n)
        this.Data = [this.Data(1:min(n, end), :); cell(max(0, n - size(this.Data, 1)), length(this.Titles))];
        this.changed(0, -1);
    end
end
end
