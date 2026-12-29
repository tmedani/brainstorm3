function varargout = bst_web_tree( varargin )
% BST_WEB_TREE: Database explorer of the web interface.
%
% USAGE:           bst_web_tree('Create')                : Create the tree that panel_protocols.m fills
%         result = bst_web_tree('Get')                   : All the nodes, for the browser
%          nodes = bst_web_tree('GetNodes', ids)         : Array of BstNode
%                  bst_web_tree('Expand', id)            : Create the files of a folder
%                  bst_web_tree('Click', id)
%                  bst_web_tree('Open', id)              : Same as a double-click
%                  bst_web_tree('Rename', id, newName)
%                  bst_web_tree('Delete', ids)
%                  bst_web_tree('Copy', ids, isCut)
%                  bst_web_tree('Paste', ids)
%                  bst_web_tree('Move', ids, id)         : Files moved with the mouse to another folder
%                  bst_web_tree('SetMode', mode)         : 'Subjects', 'StudiesSubj', 'StudiesCond'
%                  bst_web_tree('SetProtocol', iProtocol)
%                  bst_web_tree('SendChanges')           : Tell the browser if the tree changed
%
% The nodes are created by panel_protocols.m and node_create_*.m, exactly as for the desktop.
% The functions below do the same as the callbacks of the tree in panel_protocols.m.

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

eval(macro_method);
end


%% ===== CREATE =====
% The browser draws the tree: only the functions of the panel are used
function Create() %#ok<DEFNU>
    global GlobalData;
    GlobalData.Program.GUI.panels = panel_protocols('CreatePanel');
    panel_protocols('UpdateTree');
end


%% ===== GET TREE =====
function jTree = GetTree()
    ctrl = bst_get('PanelControls', 'Protocols');
    if isempty(ctrl)
        error('The database explorer is not ready.');
    end
    jTree = ctrl.jTreeProtocols;
end


%% ===== INDEX NODES =====
% List of all the nodes, with one identifier for each of them.
% The identifier does not depend on the position in the tree or on the index of the study, which changes when
% another folder is added or deleted: it is still correct after an update.
function sIndex = GetIndex()
    persistent sSave;
    jTree = GetTree();
    if ~isempty(sSave) && (sSave.jTree == jTree) && (sSave.revision == jTree.Revision)
        sIndex = sSave;
        return;
    end
    % Walk through the tree
    nodes   = cell(1, 1000);
    parents = zeros(1, 1000);
    n = 0;
    AddChildren(jTree.Root, -1);
    nodes   = nodes(1:n);
    parents = parents(1:n);
    % Identifiers
    ids = cell(1, n);
    for i = 1:n
        name = nodes{i}.FileName;
        if isempty(name)
            name = nodes{i}.Comment;
        end
        ids{i} = [nodes{i}.Type '|' name];
    end
    % Add the parent (always before its children) if the node has no file of its own: the identifier must never become
    % the one of another file (example: groups of trials with the same name in two folders, when one is deleted).
    % If several nodes have the same file, it is the same file for all of them
    isOwnFile = cellfun(@(c)~isempty(c.FileName) && ~any(strcmp(c.Type, {'datalist', 'matrixlist', 'studysubject', 'defaultstudy'})), nodes);
    [uniqueIds, iFirst, iUnique] = unique(ids); %#ok<ASGLU>
    nSame = accumarray(iUnique(:), 1);
    for i = 1:n
        if (parents(i) >= 0) && ((nSame(iUnique(i)) > 1) || ~isOwnFile(i))
            ids{i} = [ids{parents(i) + 1} '>' ids{i}];
        end
    end
    % Still the same identifier: add a number, valid only until the next change of the tree
    [uniqueIds, iFirst, iUnique] = unique(ids); %#ok<ASGLU>
    nSame = accumarray(iUnique(:), 1);
    for i = find(nSame(iUnique(:))' > 1)
        ids{i} = sprintf('%s#%d.%d', ids{i}, jTree.Revision, nnz(iUnique(1:i) == iUnique(i)));
    end
    for i = 1:n
        nodes{i}.WebId = ids{i};
    end
    sIndex.jTree    = jTree;
    sIndex.revision = jTree.Revision;
    sIndex.nodes    = nodes;
    sIndex.parents  = parents;
    sIndex.ids      = ids;
    sSave = sIndex;

    function AddChildren(node, iParent)
        for k = 1:length(node.Children)
            n = n + 1;
            if (n > length(nodes))
                nodes{2*n}   = [];
                parents(2*n) = 0;
            end
            nodes{n}   = node.Children{k};
            parents(n) = iParent;
            AddChildren(node.Children{k}, n - 1);
        end
    end
end


%% ===== GET ALL NODES =====
function result = Get() %#ok<DEFNU>
    global GlobalData;
    jTree  = GetTree();
    sIndex = GetIndex();
    nodes  = sIndex.nodes;
    result.revision = jTree.Revision;
    result.context  = GetContext();
    result.ids      = sIndex.ids;
    result.parents  = sIndex.parents;
    result.types    = cellfun(@(c)c.Type,     nodes, 'UniformOutput', 0);
    result.names    = cellfun(@(c)c.Comment,  nodes, 'UniformOutput', 0);
    result.files    = cellfun(@(c)c.FileName, nodes, 'UniformOutput', 0);
    result.marked   = find(cellfun(@(c)c.Marked, nodes)) - 1;
    result.bad      = find(cellfun(@(c)c.Modifier == 1, nodes)) - 1;
    % Folders not read yet
    result.lazy     = find(cellfun(@(c)IsLazy(c), nodes)) - 1;
    % Selection
    result.selected = {};
    for i = 1:length(jTree.SelNodes)
        result.selected{end+1} = jTree.SelNodes(i).WebId;
    end
    result.reveal = '';
    if ~isempty(jTree.Reveal)
        result.reveal = jTree.Reveal.WebId;
        jTree.Reveal  = [];
    end
    result.clickTime = ClickTime();
    result.expand = jTree.Expand;
    jTree.Expand  = '';
    % Searches: one tab for each of them, first = all the files
    ctrl = bst_get('PanelControls', 'Protocols');
    result.searches = ctrl.jTabpaneSearch.Titles;
    result.iSearch  = max(0, ctrl.jTabpaneSearch.getSelectedIndex());
    % Protocols, sorted by name
    result.mode = bst_get('Layout', 'ExplorationMode');
    names = {GlobalData.DataBase.ProtocolInfo.Comment};
    [tmp, iSort] = sort(lower(names)); %#ok<ASGLU>
    result.protocols  = names(iSort);
    result.iProtocols = iSort;
    result.iProtocol  = bst_get('iProtocol');
    result.isReadOnly = logical(bst_get('ReadOnly'));
    jTree.isChanged = false;
    jTree.isMarked  = false;
end

function res = IsLazy(node)
    res = (length(node.Children) == 1) && strcmp(node.Children{1}.Type, 'loading');
end


%% ===== GET NODES =====
function nodes = GetNodes(ids)
    if ischar(ids)
        ids = {ids};
    end
    if isempty(ids)
        error('Nothing is selected.');
    end
    sIndex = GetIndex();
    [isNode, iNodes] = ismember(ids, sIndex.ids);
    if ~all(isNode)
        jTree = GetTree();
        jTree.isChanged = true;
        error('BstWeb:NoNode', 'This item does not exist anymore in the database.');
    end
    nodes = [sIndex.nodes{iNodes}];
end


%% ===== SEND CHANGES =====
function SendChanges() %#ok<DEFNU>
    ctrl = bst_get('PanelControls', 'Protocols');
    if isempty(ctrl)
        return;
    end
    jTree = ctrl.jTreeProtocols;
    if jTree.isChanged
        sEvent = struct('revision', jTree.Revision, 'reveal', '', 'clickTime', ClickTime());
        % Node to show: all the pages receive it
        if ~isempty(jTree.Reveal)
            GetIndex();
            sEvent.reveal = jTree.Reveal.WebId;
            jTree.Reveal  = [];
        end
        bst_web('Send', 'tree', sEvent);
    elseif jTree.isMarked
        sIndex = GetIndex();
        isMarked = cellfun(@(c)c.Marked, sIndex.nodes);
        isBad    = cellfun(@(c)c.Modifier == 1, sIndex.nodes);
        bst_web('Send', 'tree.marked', struct('ids', {sIndex.ids(isMarked)}, 'bad', {sIndex.ids(isBad)}));
        jTree.isMarked = false;
    end
    if jTree.isEdit
        GetIndex();
        bst_web('Send', 'tree.edit', struct('id', jTree.SelNodes(1).WebId));
        jTree.isEdit = false;
    end
end


%% ===== SEND SNAPSHOT =====
% During a command, the page cannot ask for the new tree: send all of it.
% Not in the first second: the end of a short command also selects and opens the folders.
% The time between two of them depends on the size of the database.
%
% USAGE:  SendSnapshot(1) : Start of a command
%         SendSnapshot()
function SendSnapshot(isStart) %#ok<DEFNU>
    persistent tLast;
    persistent minDelay;
    if (nargin == 1) && isStart
        tLast = tic;
        minDelay = 1;
        return;
    end
    if isempty(bst_web('Connection')) || (~isempty(tLast) && (toc(tLast) < minDelay))
        return;
    end
    jTree = [];
    tStart = tic;
    try
        ctrl = bst_get('PanelControls', 'Protocols');
        if isempty(ctrl) || ~ctrl.jTreeProtocols.isChanged || ctrl.jTreeProtocols.isLoading
            return;
        end
        jTree = ctrl.jTreeProtocols;
        sTree = Get();
        bst_web('Send', 'tree', struct('revision', sTree.revision, 'reveal', '', 'tree', sTree));
    catch ME
        % The tree is being modified: it is sent at the end of the command
        if ~isempty(jTree)
            jTree.isChanged = true;
        end
        disp(['BST> Warning: Database explorer not updated: ' ME.message]);
    end
    minDelay = max(1, 20 * toc(tStart));
    tLast = tic;
end


%% ===== ACTIONS =====
function Select(nodes)
    jTree = GetTree();
    jTree.SelNodes = nodes;
    if (length(nodes) == 1)
        panel_protocols('UpdateSearchSelNode', nodes);
    end
end

% INPUT: id   : Node, or empty if there is nothing to do
%        time : Time of the click in the page
function Click(id, time, page) %#ok<DEFNU>
    ClickTime(time, page);
    if isempty(id)
        return;
    end
    node = GetNodes(id);
    Select(node);
    bst_call(@tree_callbacks, node, 'click');
end

% The page ignores a selection of MATLAB that is older than the last click of the user
% One time for each page: a click in a page says nothing about the clicks of another one
function times = ClickTime(time, page)
    persistent savedTimes;
    if isempty(savedTimes)
        savedTimes = struct();
    end
    if (nargin > 0)
        savedTimes = KeepRecent(savedTimes, page, double(time));
    end
    times = savedTimes;
end

function Open(id) %#ok<DEFNU>
    node = GetNodes(id);
    Select(node);
    bst_call(@tree_callbacks, node, 'doubleclick');
end

function Expand(id) %#ok<DEFNU>
    node = GetNodes(id);
    if ismember(node.Type, {'condition', 'rawcondition', 'studysubject', 'study', 'defaultstudy'}) && (node.StudyIndex ~= 0)
        panel_protocols('CreateStudyNode', node);
    end
end

function Rename(id, newName) %#ok<DEFNU>
    node = GetNodes(id);
    % The special folders start with "("
    if isempty(newName) || strcmp(node.Comment, newName) || (newName(1) == '(')
        return;
    end
    CheckReadOnly();
    bst_call(@node_rename, node, newName);
    % The browser already shows the new name: read the real one
    jTree = GetTree();
    jTree.isChanged = true;
end

function Delete(ids) %#ok<DEFNU>
    nodes = GetNodes(ids);
    if ismember(nodes(1).Type, {'subjectdb', 'studydbsubj', 'studydbcond'})
        return;
    end
    CheckReadOnly();
    % Link to raw file: delete the folder, except for spike-sorted files
    if strcmpi(nodes(1).Type, 'rawdata') && strcmpi(nodes(1).Parent.Type, 'rawcondition') && isempty(strfind(nodes(1).FileName, '_0ephys'))
        for i = 1:length(nodes)
            nodes(i) = nodes(i).Parent;
        end
    end
    bst_call(@node_delete, nodes);
end

function Copy(ids, isCut) %#ok<DEFNU>
    CheckReadOnly();
    panel_protocols('CopyNode', GetNodes(ids), isCut);
end

function Paste(ids) %#ok<DEFNU>
    CheckReadOnly();
    panel_protocols('PasteNode', GetNodes(ids));
end

% Same as protocolTreeDrop_Callback in panel_protocols.m, with the types of TreeDragTransferHandler.java
function Move(ids, id) %#ok<DEFNU>
    CheckReadOnly();
    srcNodes = GetNodes(ids);
    destNode = GetNodes({id});
    if ~ismember(lower(char(destNode.getType())), {'defaultanat', 'study', 'studysubject', 'defaultstudy', 'condition', 'rawcondition', 'subject', 'folder'}) || ...
            ~ismember(lower(char(srcNodes(1).getType())), {'data', 'datalist', 'results', 'kernel', 'timefreq', 'matrix', 'matrixlist', 'dipoles', 'channel', ...
            'noisecov', 'ndatacov', 'headmodel', 'tess', 'other', 'cortex', 'innerskull', 'outerskull', 'scalp', 'anatomy'})
        error('BstWeb:Move', 'Only files can be moved, and only to a folder.');
    end
    if panel_protocols('CopyNode', srcNodes, 1)
        panel_protocols('PasteNode', destNode);
    end
end

function CheckReadOnly()
    if bst_get('ReadOnly')
        error('BstWeb:ReadOnly', 'This protocol is open in read-only mode.');
    end
end


%% ===== SEARCH =====
function Search(action, iTab) %#ok<DEFNU>
    ctrl  = bst_get('PanelControls', 'Protocols');
    jTabs = ctrl.jTabpaneSearch;
    if ~strcmp(action, 'menu') && ((iTab < 0) || (iTab >= jTabs.getTabCount()))
        error('This search does not exist anymore.');
    end
    switch (action)
        case 'menu'
            panel_protocols('MainPopupMenu', javax.swing.JButton());
        case 'select'
            jTabs.setSelectedIndex(iTab);
        case 'close'
            panel_protocols('CloseDatabaseTab', iTab);
        case 'tabmenu'
            jTabs.setSelectedIndex(iTab);
            fcn = java_getcb(jTabs, 'MouseClickedCallback');
            bst_call(fcn, jTabs, java.awt.event.ActionEvent(jTabs, struct('Button', 3)));
    end
end


%% ===== EXPLORATION MODE =====
% Same as protocolDisplayModeChanged_Callback in gui_brainstorm.m
function SetMode(mode) %#ok<DEFNU>
    if ~ismember(mode, {'Subjects', 'StudiesSubj', 'StudiesCond'})
        error('Invalid exploration mode.');
    end
    if ~strcmpi(mode, bst_get('Layout', 'ExplorationMode'))
        bst_set('Layout', 'PreviousExplorationMode', bst_get('Layout', 'ExplorationMode'));
        bst_set('Layout', 'ExplorationMode', mode);
        panel_protocols('UpdateTree', 0);
    end
    bst_set('Clipboard', []);
end


%% ===== SET PROTOCOL =====
% Number that changes with the current protocol. The commands of a page and the menus are refused if it is not the same.
function n = GetContext() %#ok<DEFNU>
    persistent nContext;
    persistent lastProtocol;
    protocol = '';
    ProtocolInfo = bst_get('ProtocolInfo');
    if ~isempty(ProtocolInfo)
        protocol = [ProtocolInfo.Comment 10 ProtocolInfo.STUDIES];
    end
    if isempty(nContext)
        % Not the same numbers when MATLAB starts again
        nContext = round(rem(now, 1000) * 86400);
    elseif ~strcmp(protocol, lastProtocol)
        nContext = nContext + 1;
    end
    lastProtocol = protocol;
    n = nContext;
end

function SetProtocol(iProtocol) %#ok<DEFNU>
    global GlobalData;
    if (iProtocol < 1) || (iProtocol > length(GlobalData.DataBase.ProtocolInfo))
        error('This protocol does not exist.');
    end
    if ~isequal(iProtocol, bst_get('iProtocol'))
        gui_brainstorm('SetCurrentProtocol', iProtocol);
    end
end


%% ===== KEEP RECENT PAGES =====
% The page has a new name at each load: only the last pages are kept, so that this list does not grow during a long session
% USAGE:  times = KeepRecent(times, page, time)
function times = KeepRecent(times, page, time)
    MAX_PAGES = 16;
    if isfield(times, page)
        times = rmfield(times, page);
    end
    times.(page) = time;
    names = fieldnames(times);
    if (length(names) > MAX_PAGES)
        times = rmfield(times, names(1:end-MAX_PAGES));
    end
end
