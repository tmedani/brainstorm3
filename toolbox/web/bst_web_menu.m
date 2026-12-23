function varargout = bst_web_menu( varargin )
% BST_WEB_MENU: Menus of the web interface.
%
% USAGE:  items = bst_web_menu('Tree', ids)        : Right-click menu of the database explorer
%         items = bst_web_menu('Main', name)       : Menu bar: 'File', 'Colormaps', 'Update', 'Plugins', 'Help'
%         items = bst_web_menu('Open', id)         : Content of a menu that is created when it is opened
%                 bst_web_menu('Run', id, value)   : Click on a menu item
%
% The menus of the database explorer, of the colormaps and of the plugins are created by the same functions
% as on the desktop (tree_callbacks.m, bst_colormaps.m, bst_plugin.m), with the classes of web/nojava. This function converts
% them to a list for the browser, and keeps the callbacks.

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


%% ===== LIST OF CALLBACKS =====
% The identifiers are never used twice: a menu that is too old is refused
function id = Register(jItem, isReset)
    persistent Items;
    persistent nTotal;
    persistent context;
    if isempty(nTotal)
        nTotal = 0;
        Items  = {};
    end
    if (nargin >= 2) && isReset
        nTotal = nTotal + length(Items);
        Items  = {};
        context = bst_web_tree('GetContext');
        id = 0;
    elseif isnumeric(jItem)
        % Get item
        i = jItem - nTotal;
        % The functions of the menu use the files of the protocol that was selected when it was opened
        if (i < 1) || (i > length(Items)) || ~isequal(context, bst_web_tree('GetContext'))
            error('BstWeb:OldMenu', 'This menu is too old. Open it again.');
        end
        id = Items{i};
    else
        Items{end+1} = jItem;
        id = nTotal + length(Items);
    end
end


%% ===== TREE MENU =====
function items = Tree(ids) %#ok<DEFNU>
    Register([], 1);
    nodes  = bst_web_tree('GetNodes', ids);
    jPopup = tree_callbacks(nodes, 'popup');
    items  = {};
    if ~isempty(jPopup)
        items = Convert(jPopup);
    end
end


%% ===== OPEN MENU =====
function items = Open(id) %#ok<DEFNU>
    jMenu = Register(id);
    RunCallback(jMenu, 'MenuSelectedCallback');
    items = Convert(jMenu);
end


%% ===== RUN MENU =====
function Run(id, value) %#ok<DEFNU>
    jItem = Register(id);
    if isa(jItem, 'javax.swing.JSpinner')
        jItem.Model.setValue(max(jItem.Model.Minimum, min(jItem.Model.Maximum, double(value))));
        RunCallback(jItem.Model, 'StateChangedCallback');
        return;
    end
    if ~jItem.isEnabled()
        return;
    end
    % With Java, the selection changes before the callback
    if isa(jItem, 'javax.swing.JRadioButtonMenuItem')
        jItem.setSelected(1);
    elseif isa(jItem, 'javax.swing.JCheckBoxMenuItem')
        jItem.setSelected(~jItem.isSelected());
    end
    RunCallback(jItem, 'ActionPerformedCallback');
end

function RunCallback(jObj, callbackName)
    fcn = java_getcb(jObj, callbackName);
    if isempty(fcn)
        return;
    end
    args = {};
    if iscell(fcn)
        args = fcn(2:end);
        fcn  = fcn{1};
    end
    bst_call(fcn, jObj, java.awt.event.ActionEvent(jObj), args{:});
end


%% ===== CONVERT MENU =====
function items = Convert(jMenu)
    items = {};
    for i = 1:length(jMenu.Items)
        jItem = jMenu.Items{i};
        if ~jItem.isVisible()
            continue;
        end
        if isa(jItem, 'javax.swing.JSeparator')
            items{end+1} = struct('kind', 'separator'); %#ok<AGROW>
            continue;
        end
        % Contrast, brightness: one label and one spinner in a panel
        if isa(jItem, 'javax.swing.JPanel')
            isSpinner = cellfun(@(c)isa(c, 'javax.swing.JSpinner'), jItem.Items);
            isLabel   = cellfun(@(c)isa(c, 'javax.swing.JLabel'), jItem.Items);
            if any(isSpinner) && any(isLabel)
                jSpinner = jItem.Items{find(isSpinner, 1)};
                item = struct('kind', 'spinner', 'id', Register(jSpinner));
                item.text  = jItem.Items{find(isLabel, 1)}.getText();
                item.value = jSpinner.Model.Value;
                item.min   = jSpinner.Model.Minimum;
                item.max   = jSpinner.Model.Maximum;
                item.step  = jSpinner.Model.Step;
                items{end+1} = item; %#ok<AGROW>
            end
            continue;
        end
        item = struct();
        item.text    = jItem.getText();
        item.enabled = jItem.isEnabled();
        if ~isempty(jItem.ToolTip)
            item.tooltip = jItem.ToolTip;
        end
        if isa(jItem.Icon, 'javax.swing.ImageIcon')
            [tmp, item.icon] = fileparts(jItem.Icon.FileName); %#ok<ASGLU>
        end
        if ~isempty(jItem.Color)
            item.color = round(255 * jItem.Color.RGB);
        end
        if isa(jItem, 'javax.swing.JMenu')
            item.kind = 'menu';
            if isfield(jItem.Callbacks, 'MenuSelectedCallback')
                item.id = Register(jItem);
            else
                item.items = Convert(jItem);
            end
        else
            item.kind = 'item';
            item.id   = Register(jItem);
            if isa(jItem, 'javax.swing.JCheckBoxMenuItem') || isa(jItem, 'javax.swing.JRadioButtonMenuItem')
                item.kind    = 'check';
                item.isRadio = isa(jItem, 'javax.swing.JRadioButtonMenuItem');
                item.checked = jItem.isSelected();
            end
            if isa(jItem, 'javax.swing.JMenuItem') && ~isempty(jItem.Accelerator)
                item.shortcut = GetShortcut(jItem.Accelerator);
            end
        end
        items{end+1} = item; %#ok<AGROW>
    end
end


%% ===== KEYBOARD SHORTCUT =====
% key = {keyCode, modifiers}, see java_keystroke.m
function str = GetShortcut(key)
    import java.awt.event.KeyEvent;
    switch (key{1})
        case KeyEvent.VK_DELETE,  str = 'Delete';
        case KeyEvent.VK_ENTER,   str = 'Enter';
        case KeyEvent.VK_ESCAPE,  str = 'Esc';
        case KeyEvent.VK_F2,      str = 'F2';
        case KeyEvent.VK_F5,      str = 'F5';
        otherwise,                str = char(key{1});
    end
    if (key{2} == KeyEvent.CTRL_MASK)
        str = ['Ctrl+' str];
    end
end


%% ===== MENU BAR =====
% The menus of gui_brainstorm.m. The windows that are not available in the browser yet are disabled.
function items = Main(menuName) %#ok<DEFNU>
    import org.brainstorm.icon.*;
    Register([], 1);
    jMenu = javax.swing.JPopupMenu();
    switch (menuName)
        case 'File'
            AddItem(jMenu, 'New protocol', IconLoader.ICON_FOLDER_NEW, @(h,ev)bst_web_edit('Protocol'));
            jSub = AddMenu(jMenu, 'Load protocol', IconLoader.ICON_FOLDER_OPEN);
                AddItem(jSub, 'Load from folder',       IconLoader.ICON_FOLDER_OPEN, []);
                AddItem(jSub, 'Load from zip file',     IconLoader.ICON_FOLDER_OPEN, @(h,ev)import_protocol());
                AddItem(jSub, 'Import subject from zip', IconLoader.ICON_SUBJECT_NEW, @(h,ev)import_subject());
                jSub.addSeparator();
                AddItem(jSub, 'Import BIDS dataset',    IconLoader.ICON_FOLDER_OPEN, []);
                jSub.addSeparator();
                AddItem(jSub, 'Change database folder', IconLoader.ICON_EXPLORER, []);
            jSub = AddMenu(jMenu, 'Export protocol', IconLoader.ICON_SAVE);
                AddItem(jSub, 'Copy raw files to database', IconLoader.ICON_RAW_DATA, []);
                AddItem(jSub, 'Export as zip file',         IconLoader.ICON_SAVE, @(h,ev)export_protocol());
            AddItem(jMenu, 'Rename protocol', IconLoader.ICON_EDIT, @(h,ev)db_rename_protocol());
            jSub = AddMenu(jMenu, 'Delete protocol', IconLoader.ICON_DELETE);
                AddItem(jSub, 'Remove all files',          IconLoader.ICON_DELETE, @(h,ev)db_delete_protocol(1, 1));
                AddItem(jSub, 'Only detach from database', IconLoader.ICON_DELETE, @(h,ev)db_delete_protocol(1, 0));
            jMenu.addSeparator();
            AddItem(jMenu, 'New subject', IconLoader.ICON_SUBJECT_NEW, @(h,ev)db_edit_subject());
            jMenu.addSeparator();
            AddItem(jMenu, 'Report viewer',        IconLoader.ICON_PROCESS, []);
            AddItem(jMenu, 'Reload last pipeline', IconLoader.ICON_RELOAD, []);
            AddItem(jMenu, 'Edit preferences',     IconLoader.ICON_PROPERTIES, @(h,ev)bst_web_edit('Preferences'));
            jMenu.addSeparator();
            jSub = AddMenu(jMenu, 'Digitize', IconLoader.ICON_CHANNEL);
                AddItem(jSub, 'Digitizer',  IconLoader.ICON_CHANNEL, []);
                AddItem(jSub, '3D scanner', IconLoader.ICON_SNAPSHOT, []);
            AddItem(jMenu, 'Batch MRI fiducials', IconLoader.ICON_LOBE, []);
        case 'Colormaps'
            bst_colormaps('CreateAllMenus', jMenu, [], 1);
        case 'Update'
            AddItem(jMenu, 'Update Brainstorm', IconLoader.ICON_RELOAD, []);
            jMenu.addSeparator();
            jSub = AddMenu(jMenu, 'Reproducibility', IconLoader.ICON_PROCESS);
                AddItem(jSub, 'Export software environment', IconLoader.ICON_SAVE, []);
        case 'Plugins'
            CreatePluginMenu(jMenu);
        case 'Help'
            AddItem(jMenu, 'Usage statistics', IconLoader.ICON_TS_DISPLAY, []);
            AddItem(jMenu, 'System info',      IconLoader.ICON_SCREEN1, @(h,ev)view_text(bst_systeminfo(), 'System info'));
            jMenu.addSeparator();
            AddItem(jMenu, 'License',          IconLoader.ICON_EDIT, @(h,ev)bst_web('ShowText', 'License', ReadLicense()));
            AddItem(jMenu, 'Release notes',    IconLoader.ICON_EDIT, @(h,ev)view_text({...
                bst_fullfile(bst_get('BrainstormDocDir'), 'updates.txt'), ...
                bst_fullfile(bst_get('BrainstormDocDir'), 'updates_2020.txt')}, 'Release notes', 1));
            jMenu.addSeparator();
            AddItem(jMenu, 'Workshop preparation', IconLoader.ICON_SCREEN1, []);
            jMenu.addSeparator();
            jSub = AddMenu(jMenu, 'Guidelines', IconLoader.ICON_FOLDER_OPEN);
                AddItem(jSub, 'Epileptogenicity maps', IconLoader.ICON_EDIT, []);
        otherwise
            error(['Unknown menu: ' menuName]);
    end
    items = Convert(jMenu);
end

function jSub = AddMenu(jMenu, text, icon)
    jSub = gui_component('Menu', jMenu, [], text, icon);
end

function AddItem(jMenu, text, icon, fcn)
    jItem = gui_component('MenuItem', jMenu, [], text, icon, [], fcn);
    if isempty(fcn)
        jItem.setEnabled(0);
        jItem.setToolTipText('Not available in the browser yet');
    end
end

% Same functions as on the desktop. The menu is created again each time: it includes the new user defined plugins.
function CreatePluginMenu(jMenu)
    global GlobalData;
    prevMenus = [];
    if isfield(GlobalData.Program, 'GUI') && isfield(GlobalData.Program.GUI, 'pluginMenus')
        prevMenus = GlobalData.Program.GUI.pluginMenus;
    end
    GlobalData.Program.GUI.pluginMenus = bst_plugin('MenuCreate', jMenu, [], [], []);
    % All the menus exist already: with an empty menu, this only updates their status
    bst_plugin('MenuUpdate', javax.swing.JPopupMenu(), []);
    jPlugs = GlobalData.Program.GUI.pluginMenus;
    GlobalData.Program.GUI.pluginMenus = prevMenus;
    for i = 1:length(jPlugs)
        % MATLAB figure
        jPlugs(i).usage.setEnabled(0);
        jPlugs(i).usage.setToolTipText('Not available in the browser yet');
    end
end

% The license is a HTML file: keep only the text
function str = ReadLicense()
    str = fileread(bst_fullfile(bst_get('BrainstormDocDir'), 'license.html'));
    str = regexprep(str, '<(style|script|title)[^>]*>.*?</\1>', '', 'ignorecase');
    str = regexprep(str, '<(br|/p|/h\d|/li|/div)[^>]*>', char(10), 'ignorecase');
    str = regexprep(str, '<[^>]*>', '');
    str = strrep(strrep(strrep(strrep(strrep(str, '&nbsp;', ' '), '&quot;', '"'), '&lt;', '<'), '&gt;', '>'), '&amp;', '&');
    str = strtrim(regexprep(str, '\n\s*\n(\s*\n)+', [char(10) char(10)]));
end
