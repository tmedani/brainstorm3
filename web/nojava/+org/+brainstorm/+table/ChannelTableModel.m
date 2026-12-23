classdef ChannelTableModel < javax.swing.table.DefaultTableModel
% CHANNELTABLEMODEL: Stand-in for org.brainstorm.table.ChannelTableModel when MATLAB runs without Java (web interface).
% Table of the channel editor.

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

methods
    function this = ChannelTableModel(jTable, data, titles, isEditable) %#ok<INUSL>
        % Positions {x; y; z}: [x; y; z]
        isPos = cellfun(@iscell, data);
        data(isPos) = cellfun(@cell2mat, data(isPos), 'UniformOutput', 0);
        isText = cellfun(@(c)isa(c, 'java.lang.String'), data);
        data(isText) = cellfun(@char, data(isText), 'UniformOutput', 0);
        this.Data   = data;
        this.Titles = titles(:)';
        if (nargin >= 4)
            this.IsEditable = logical(isEditable(:)');
        end
    end
    % The indices of the channels were modified: move the channels to the new position, and number them again
    function sortIndices(this, iColIndex, iColName) %#ok<INUSD>
        ind = cellfun(@double, this.Data(:, iColIndex + 1))';
        pos = 1:length(ind);
        if isequal(ind, pos)
            return;
        end
        [tmp, iSort] = sort(ind + 0.5 * sign(ind - pos)); %#ok<ASGLU>
        this.Data = this.Data(iSort, :);
        this.Data(:, iColIndex + 1) = num2cell(uint32(pos))';
        if ~isempty(this.Owner)
            this.Owner.touch();
        end
    end
end
end
