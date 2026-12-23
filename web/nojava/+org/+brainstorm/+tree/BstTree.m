classdef BstTree < javax.swing.JComponent
% BSTTREE: Stand-in for org.brainstorm.tree.BstTree when MATLAB runs without Java (web interface).
%
% The database explorer (panel_protocols.m) writes in this object. The web browser reads it with
% bst_web_tree.m. The object is also its own model: getModel() returns the object itself.
%
% The lists of files to process (panel_nodelist.m) are also trees: they are displayed as the other controls,
% see bst_web_panel.m.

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
    Root      = [];      % First node, never displayed
    SelNodes  = [];      % Selected nodes
    Revision  = 0;       % Incremented when the list of nodes changes
    isChanged = false;   % True if the browser has to read the nodes again
    isLoading = false;   % True while Brainstorm creates the nodes again: the tree is not complete
    isMarked  = false;   % True if the marked nodes changed
    Reveal    = [];      % Node that the browser has to expand, or []
    isEdit    = false;   % True if the browser has to edit the name of the selected node
    Expand    = '';      % 'all' or 'none' if the browser has to open or close all the folders
end
properties (Constant)
    SINGLE_TREE_SELECTION        = 1;
    CONTIGUOUS_TREE_SELECTION    = 2;
    DISCONTIGUOUS_TREE_SELECTION = 4;
end
methods
    function this = BstTree(varargin)
        this.Root = org.brainstorm.tree.BstNode('root', 'root');
    end

    % ===== NODES =====
    function setLoading(this, isLoading)
        this.isLoading = logical(isLoading);
        if isLoading
            this.Root.removeAllChildren();
            this.SelNodes = [];
        end
        this.reload();
    end
    function model = getModel(this)
        model = this;
    end
    function node = getRoot(this)
        node = this.Root;
    end
    function reload(this, varargin)
        this.Revision  = this.Revision + 1;
        this.isChanged = true;
        this.touch();
    end
    function refresh(this)
        this.reload();
        this.fire('TreeStructureChangedCallback');
    end
    function updateUI(this)
        this.touch();
    end
    function nodes = getNodes(this)
        nodes = [this.Root.Children{:}];
    end
    function removeAllNodes(this)
        this.Root.removeAllChildren();
        this.SelNodes = [];
        this.refresh();
    end
    function removeSelectedNodes(this)
        for i = 1:length(this.SelNodes)
            this.SelNodes(i).removeFromParent();
        end
        this.SelNodes = [];
        this.refresh();
    end
    function nodes = getPathToRoot(~, node)
        nodes = node.getPath();
    end
    function repaint(this)
        this.isMarked = true;
    end

    % ===== SELECTION =====
    % The object is also its own selection model
    function model = getSelectionModel(this)
        model = this;
    end
    function paths = getSelectionPaths(this)
        paths = [];
        for i = 1:length(this.SelNodes)
            paths = [paths, javax.swing.tree.TreePath(this.SelNodes(i).getPath())]; %#ok<AGROW>
        end
    end
    function path = getSelectionPath(this)
        path = [];
        if ~isempty(this.SelNodes)
            path = javax.swing.tree.TreePath(this.SelNodes(1).getPath());
        end
    end
    function setSelectionPath(this, path)
        if isempty(path)
            if ~isempty(this.SelNodes)
                this.SelNodes = [];
                this.touch();
            end
            return;
        end
        this.SelNodes  = path.getLastPathComponent();
        this.Reveal    = this.SelNodes;
        this.isChanged = true;
        % Same as when the user selects one node
        panel_protocols('UpdateSearchSelNode', this.SelNodes);
    end
    function res = isPathSelected(this, path)
        res = ~isempty(this.SelNodes) && any(this.SelNodes == path.getLastPathComponent());
    end

    % ===== DISPLAY: DONE BY THE BROWSER =====
    function expandPath(this, path)
        node = path.getLastPathComponent();
        % Same as in protocolTreeExpand_Callback: the content of the folders is read when they are opened
        if ismember(node.Type, {'condition', 'rawcondition', 'studysubject', 'study', 'defaultstudy'}) && (node.StudyIndex ~= 0)
            panel_protocols('CreateStudyNode', node);
        end
        this.Reveal    = node;
        this.isChanged = true;
    end
    function collapsePath(~, varargin),        end
    function scrollPathToVisible(~, varargin), end
    function setCursor(~, varargin),           end
    % Only used to open or close all the folders, see panel_protocols('ExpandAll')
    function n = getRowCount(~)
        n = 1;
    end
    function expandRow(this, varargin)
        this.Expand    = 'all';
        this.isChanged = true;
    end
    function collapseRow(this, varargin)
        this.Expand    = 'none';
        this.isChanged = true;
    end
    function setSelectionMode(~, varargin),    end
    function setEditable(~, varargin),         end
    function setRowHeight(~, varargin),        end
    function setToggleClickCount(~, varargin), end
    function jEditor = getCellEditor(~)
        jEditor = javax.swing.JTextField();
    end
    function res = isEditing(~)
        res = false;
    end
    function startEditingAtPath(this, path)
        this.SelNodes = path.getLastPathComponent();
        this.isEdit   = true;
    end
end
end
