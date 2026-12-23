classdef DefaultListModel < handle
% DEFAULTLISTMODEL: Stand-in for javax.swing.DefaultListModel when MATLAB runs without Java (web interface).
% Elements of a list: text or org.brainstorm.list.BstListItem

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
    Values = {};
    Owner  = [];            % javax.swing.JList
end
methods
    function changed(this)
        if ~isempty(this.Owner)
            this.Owner.listChanged();
        end
    end
    function addElement(this, item)
        this.Values{end+1} = item;
        this.changed();
    end
    function add(this, i, item)
        this.Values = [this.Values(1:i), {item}, this.Values(i+1:end)];
        if ~isempty(this.Owner)
            this.Owner.elementAdded(i);
        end
    end
    function insertElementAt(this, item, i)
        this.add(i, item);
    end
    function item = remove(this, i)
        item = this.Values{i + 1};
        this.Values(i + 1) = [];
        if ~isempty(this.Owner)
            this.Owner.elementRemoved(i);
        end
    end
    function isFound = removeElement(this, item)
        i = find(cellfun(@(c)isequal(c, item), this.Values), 1);
        isFound = ~isempty(i);
        if isFound
            this.remove(i - 1);
        end
    end
    function removeAllElements(this)
        this.Values = {};
        this.changed();
    end
    function clear(this)
        this.removeAllElements();
    end
    function set(this, i, item)
        this.Values{i + 1} = item;
        this.changed();
    end
    function setElementAt(this, item, i)
        this.set(i, item);
    end
    function n = getSize(this)
        n = length(this.Values);
    end
    function n = size(this, varargin)
        if (nargin == 1) && (numel(this) == 1)
            n = length(this.Values);
        else
            n = builtin('size', this, varargin{:});
        end
    end
    % Compared with the previous list in panel_stat.m
    function str = toString(this)
        str = ['[', strjoin(cellfun(@GetText, this.Values, 'UniformOutput', 0), ', '), ']'];
    end
    function str = char(this)
        str = this.toString();
    end
    function item = getElementAt(this, i)
        item = this.Values{i + 1};
    end
    function item = elementAt(this, i)
        item = this.Values{i + 1};
    end
    function item = get(this, i)
        item = this.Values{i + 1};
    end
end
end

function str = GetText(item)
    if isobject(item)
        str = char(item.toString());
    else
        str = char(string(item));
    end
end
