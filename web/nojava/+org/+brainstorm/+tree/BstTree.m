classdef BstTree < javax.swing.JComponent
% BSTTREE: Stand-in for org.brainstorm.tree.BstTree when MATLAB runs without Java (web interface).
%
% The database explorer (panel_protocols.m) writes in this object. The web browser reads it with
% bst_web_tree.m. The object is also its own model: getModel() returns the object itself.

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
    isMarked  = false;   % True if the marked nodes changed
    Reveal    = [];      % Node that the browser has to expand, or []
    isEdit    = false;   % True if the browser has to edit the name of the selected node
end
methods
    function this = BstTree(varargin)
        this.Root = org.brainstorm.tree.BstNode('root', 'root');
    end

    % ===== NODES =====
    function setLoading(this, isLoading)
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
    end
    function nodes = getPathToRoot(~, node)
        nodes = node.getPath();
    end
    function repaint(this)
        this.isMarked = true;
    end

    % ===== SELECTION =====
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
        this.Reveal    = path.getLastPathComponent();
        this.isChanged = true;
    end
    function collapsePath(~, varargin),        end
    function scrollPathToVisible(~, varargin), end
    function setCursor(~, varargin),           end
    function n = getRowCount(~)
        n = 0;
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
