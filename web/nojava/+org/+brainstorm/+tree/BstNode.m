classdef BstNode < handle
% BSTNODE: Node of the database explorer, when MATLAB runs without Java (web interface).
%
% Same methods as the Java class org.brainstorm.tree.BstNode, for the functions of toolbox/tree.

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
    Type       = '';
    Comment    = '';
    FileName   = '';
    ItemIndex  = 0;
    StudyIndex = 0;
    Modifier   = 0;
    Marked     = false;
    UserObject = [];
    Children   = {};
    Parent     = [];
    WebId      = '';    % Identifier used by the browser, see bst_web_tree.m
end

methods
    function this = BstNode(nodeType, comment, fileName, iItem, iStudy, modifier)
        if (nargin >= 1), this.Type       = char(nodeType);   end
        if (nargin >= 2), this.Comment    = char(comment);    end
        if (nargin >= 3), this.FileName   = char(fileName);   end
        if (nargin >= 4), this.ItemIndex  = double(iItem);    end
        if (nargin >= 5), this.StudyIndex = double(iStudy);   end
        if (nargin >= 6), this.Modifier   = double(modifier); end
    end

    % ===== PROPERTIES =====
    function value = getType(this),       value = this.Type;       end
    function value = getComment(this),    value = this.Comment;    end
    function value = getFileName(this),   value = this.FileName;   end
    function value = getItemIndex(this),  value = this.ItemIndex;  end
    function value = getStudyIndex(this), value = this.StudyIndex; end
    function value = getModifier(this),   value = this.Modifier;   end
    function value = getUserObject(this), value = this.UserObject; end
    function value = isMarked(this),      value = this.Marked;     end
    function value = toString(this),      value = org.brainstorm.tree.BstString(this.Comment); end
    function setType(this, value),       this.Type       = char(value);    end
    function setComment(this, value),    this.Comment    = char(value);    end
    function setFileName(this, value),   this.FileName   = char(value);    end
    function setItemIndex(this, value),  this.ItemIndex  = double(value);  end
    function setStudyIndex(this, value), this.StudyIndex = double(value);  end
    function setModifier(this, value),   this.Modifier   = double(value);  end
    function setUserObject(this, value), this.UserObject = value;          end
    function setMarked(this, value),     this.Marked     = logical(value); end

    % ===== COPY: WITHOUT PARENT AND CHILDREN =====
    function node = clone(this)
        node = org.brainstorm.tree.BstNode(this.Type, this.Comment, this.FileName, this.ItemIndex, this.StudyIndex, this.Modifier);
        node.Marked     = this.Marked;
        node.UserObject = this.UserObject;
    end

    % ===== PARENT AND CHILDREN =====
    function node = add(this, varargin)
        % add(node), or add(type, comment, fileName, iItem, iStudy, modifier)
        if isa(varargin{1}, 'org.brainstorm.tree.BstNode')
            node = varargin{1};
            node.Parent = this;
            this.Children{end+1} = node;
        % Several nodes at once: list of values for each property
        elseif iscell(varargin{1})
            node = org.brainstorm.tree.BstNode.empty;
            for i = 1:length(varargin{1})
                node(i) = this.add(varargin{1}{i}, varargin{2}{i}, varargin{3}{i}, varargin{4}(i), varargin{5}(i), varargin{6}(i));
            end
        else
            node = this.add(org.brainstorm.tree.BstNode(varargin{:}));
        end
    end
    function insert(this, node, pos)
        node.Parent = this;
        this.Children = [this.Children(1:pos), {node}, this.Children(pos+1:end)];
    end
    function removeAllChildren(this)
        this.Children = {};
    end
    function removeFromParent(this)
        if ~isempty(this.Parent)
            isThis = cellfun(@(c)(c == this), this.Parent.Children);
            this.Parent.Children(isThis) = [];
            this.Parent = [];
        end
    end
    function sortChildren(this)
        [tmp, iSort] = sort(cellfun(@(c)lower(c.Comment), this.Children, 'UniformOutput', 0)); %#ok<ASGLU>
        this.Children = this.Children(iSort);
    end
    function n = getChildCount(this)
        n = length(this.Children);
    end
    function node = getChildAt(this, i)
        node = this.Children{i + 1};
    end
    function node = getParent(this)
        node = this.Parent;
    end
    function n = getLevel(this)
        n = 0;
        node = this.Parent;
        while ~isempty(node)
            n = n + 1;
            node = node.Parent;
        end
    end
    function node = findChild(this, nodeType, iStudy, iItem, isRecursive)
        node = [];
        if (nargin < 5)
            isRecursive = 1;
        end
        for i = 1:length(this.Children)
            child = this.Children{i};
            if (isempty(nodeType) || strcmpi(child.Type, char(nodeType))) && ((iStudy == -1) || (child.StudyIndex == iStudy)) && ((iItem == -1) || (child.ItemIndex == iItem))
                node = child;
                return;
            end
            if isRecursive
                node = child.findChild(nodeType, iStudy, iItem, isRecursive);
                if ~isempty(node)
                    return;
                end
            end
        end
    end
    function node = findAncestor(this, nodeType, iStudy, iItem)
        % Use -1 to ignore iStudy or iItem
        if (nargin < 4)
            iItem = -1;
        end
        if (nargin < 3)
            iStudy = -1;
        end
        node = this.Parent;
        while ~isempty(node) && ~(strcmpi(node.Type, char(nodeType)) && ((iStudy == -1) || (node.StudyIndex == iStudy)) && ((iItem == -1) || (node.ItemIndex == iItem)))
            node = node.Parent;
        end
    end
    function nodes = getPath(this)
        nodes = this;
        while ~isempty(nodes(1).Parent)
            nodes = [nodes(1).Parent, nodes]; %#ok<AGROW>
        end
    end
end
end
