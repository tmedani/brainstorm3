function test_nojava(BstDir, OutFile, RefFile)
% TEST_NOJAVA: Tree and right-click menus of the test database, saved as JSON.
%
% USAGE:  test_nojava(BstDir, OutFile)           : Save the tree and all the menus in OutFile
%         test_nojava(BstDir, OutFile, RefFile)  : Compare also with the results of another MATLAB
%
% INPUT:
%    - BstDir   : Folder of brainstorm.m
%    - OutFile  : JSON file to create
%    - RefFile  : JSON file created by this function, usually with Java
%
% The same code runs with Java (desktop) and without Java (web interface).
% The user folder is in the environment variable BST_WEB_HOME (see create_test_database.m).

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


% Start Brainstorm without any window
isJava = usejava('jvm');
cd(BstDir);
if isJava
    java.lang.System.setProperty('user.home', getenv('BST_WEB_HOME'));
    brainstorm('server', 'local');
else
    % Same start as the web interface
    brainstorm('setpath');
    bst_web('Init', BstDir, 'local', []);
end
if ~bst_get('isProtocolLoaded')
    db_load_protocol(bst_get('iProtocol'));
end
% With Java: the real Java classes must be used
if isJava && ~isempty(which('-all', 'javax.swing.JMenuItem')) && isobject(javax.swing.JMenuItem('x'))
    error('The replacement classes of web/nojava are used while Java is available.');
end

% ===== TREE =====
root = org.brainstorm.tree.BstNode('root', 'root');
node_create_db_studies(root, 'subject', []);
nodeCond = org.brainstorm.tree.BstNode('root', 'By condition');
node_create_db_studies(nodeCond, 'condition', []);
root.add(nodeCond);
% Order of the names
nodeSort = org.brainstorm.tree.BstNode('root', 'Sort');
for name = {'run_2', 'Run10', 'run', 'Run-1', 'RUN', '(Common files)', 'run2', 'b', 'A'}
    nodeSort.add(org.brainstorm.tree.BstNode('condition', name{1}, name{1}, 0, 1));
end
nodeSort.sortChildren();
root.add(nodeSort);
sStudies = bst_get('ProtocolStudies');
for i = 1:length(sStudies.Study)
    node = org.brainstorm.tree.BstNode('study', sStudies.Study(i).Name, sStudies.Study(i).FileName, 0, i);
    node_create_study(node, [], sStudies.Study(i), i, 1, 0, []);
    root.add(node);
end
sSubjects = bst_get('ProtocolSubjects');
node = org.brainstorm.tree.BstNode('subject', '(Default anatomy)', sSubjects.DefaultSubject.FileName, 0, 0);
node_create_subject(node, [], sSubjects.DefaultSubject, 0, []);
root.add(node);
nodes = GetAllNodes(root);
tree = cell(1, length(nodes));
for i = 1:length(nodes)
    tree{i} = [char(nodes{i}.getType()) '|' char(nodes{i}.getComment()) '|' char(nodes{i}.getFileName())];
end

% ===== ERROR MESSAGES =====
% Errors caused by the missing Java, in R2024a and R2026b
for msg = {'Unable to resolve the name ''java.awt.GridBagLayout''.', 'Unrecognized function or variable ''se.datadosen.component.RiverLayout''.', ...
           'Line 148: Unrecognized method, property, or field ''getImage'' for class ''javax.swing.ImageIcon''.', ...
           'No class javax.swing.JPanel can be located on the Java class path.', ['Cannot initialize Java Virtual Machine.' 10 'MATLAB Java services cannot be initialized.'], ...
           'Line 61:  figure (line 61) This functionality is not supported under the -nojvm startup option.', ...
           'Support for Java user interfaces is required, which is not available on this platform.', ...
           'Undefined variable "org" or class "org.brainstorm.icon.IconLoader.ICON_OK".'}
    assert(~strcmp(bst_web('CleanMessage', msg{1}), msg{1}), 'Not recognized: %s', msg{1});
end
% Other errors: not changed, even with the same words in the name of a file
for msg = {'Could not rename folder "/data/Subject01/java.test".', 'File not found: /data/org.brainstorm.test/JVM/data.mat', ...
           'Unrecognized function or variable ''sProcess''.', 'The variable ''javax'' is empty.'}
    assert(strcmp(bst_web('CleanMessage', msg{1}), msg{1}), 'Changed: %s', msg{1});
end

% ===== MENUS =====
% One menu for each type of node
menus = struct();
nFail = 0;
menuTime = [];
for i = 1:length(nodes)
    nodeType = char(nodes{i}.getType());
    if isfield(menus, nodeType)
        continue;
    end
    try
        tStart = tic;
        jPopup = tree_callbacks(nodes{i}, 'popup');
        menuTime(end+1) = toc(tStart) * 1000; %#ok<AGROW>
        menus.(nodeType) = {};
        if ~isempty(jPopup)
            menus.(nodeType) = GetItems(jPopup);
        end
    catch ME
        nFail = nFail + 1;
        fprintf('FAILED menu %s: %s (%s:%d)\n', nodeType, strtok(ME.message, 10), ME.stack(1).name, ME.stack(1).line);
    end
end
fprintf('Java=%d, %d nodes, %d menus, %d failed, median %1.0f ms, max %1.0f ms\n', isJava, length(nodes), length(fieldnames(menus)), nFail, median(menuTime), max(menuTime));

% ===== SAVE AND COMPARE =====
fid = fopen(OutFile, 'w');
fwrite(fid, unicode2native(jsonencode(struct('tree', {tree}, 'menus', menus)), 'UTF-8'));
fclose(fid);
if (nargin >= 3)
    isSame = isequal(fileread(OutFile), fileread(RefFile));
    fprintf('Same as %s: %d\n', RefFile, isSame);
    if ~isSame
        error('The tree or the menus are different.');
    end
end
if (nFail > 0)
    error('Some menus could not be created.');
end
brainstorm stop
end


%% ===== GET ALL THE NODES =====
function nodes = GetAllNodes(node)
    nodes = {node};
    for i = 0:node.getChildCount()-1
        nodes = [nodes, GetAllNodes(node.getChildAt(i))]; %#ok<AGROW>
    end
end


%% ===== GET MENU ITEMS =====
function items = GetItems(jMenu)
    items = {};
    isMenu = isa(jMenu, 'javax.swing.JMenu');
    if isMenu
        nItems = jMenu.getMenuComponentCount();
    else
        nItems = jMenu.getComponentCount();
    end
    for i = 0:nItems-1
        if isMenu
            jItem = jMenu.getMenuComponent(i);
        else
            jItem = jMenu.getComponent(i);
        end
        item = struct();
        if isa(jItem, 'javax.swing.JMenu')
            item.kind    = 'menu';
            item.text    = char(jItem.getText());
            item.enabled = logical(jItem.isEnabled());
            item.items   = GetItems(jItem);
        elseif isa(jItem, 'javax.swing.JMenuItem')
            item.kind        = 'item';
            item.text        = char(jItem.getText());
            item.enabled     = logical(jItem.isEnabled());
            item.checked     = logical(jItem.isSelected());
            item.hasCallback = ~isempty(java_getcb(jItem, 'ActionPerformedCallback'));
            item.hasIcon     = ~isempty(jItem.getIcon());
        else
            item.kind = 'separator';
        end
        items{end+1} = item; %#ok<AGROW>
    end
end
