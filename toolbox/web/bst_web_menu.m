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


%% ===== MENU OF A FIGURE OR OF A PANEL =====
function items = Popup(jPopup) %#ok<DEFNU>
    Register([], 1);
    items = Convert(jPopup);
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
    if ~jItem.isEnabled()
        return;
    end
    if isa(jItem, 'javax.swing.JSpinner')
        jItem.Model.setValue(max(jItem.Model.Minimum, min(jItem.Model.Maximum, double(value))));
        RunCallback(jItem.Model, 'StateChangedCallback');
        return;
    elseif isa(jItem, 'javax.swing.JSlider')
        jItem.setValue(value);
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
        % Numbers in a panel (contrast, brightness, size of the labels...): each one follows its label
        if isa(jItem, 'javax.swing.JPanel')
            text = '';
            for k = 1:length(jItem.Items)
                jComp = jItem.Items{k};
                if isa(jComp, 'javax.swing.JSpinner')
                    items{end+1} = struct('kind', 'spinner', 'id', Register(jComp), 'text', text, 'enabled', jComp.isEnabled(), 'value', jComp.Model.Value, ...
                        'min', jComp.Model.Minimum, 'max', jComp.Model.Maximum, 'step', jComp.Model.Step); %#ok<AGROW>
                elseif isa(jComp, 'javax.swing.JSlider')
                    items{end+1} = struct('kind', 'spinner', 'id', Register(jComp), 'text', text, 'enabled', jComp.isEnabled(), 'value', jComp.Value, ...
                        'min', jComp.Minimum, 'max', jComp.Maximum, 'step', 1, 'isSlider', true); %#ok<AGROW>
                elseif isa(jComp, 'javax.swing.JLabel') && ((k == 1) || ~isa(jItem.Items{k-1}, 'javax.swing.JSlider'))
                    % The label after a slider is its value
                    text = jComp.getText();
                end
            end
            continue;
        end
        % Tools of the windows of MATLAB
        if ismember(jItem.getText(), {'Matlab controls', 'Plot edit toolbar', 'Dock figure'})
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
% key = {keyCode, modifiers}, see KeyStroke.m
function str = GetShortcut(key)
    persistent names;
    if isempty(names)
        names = containers.Map({8, 9, 10, 27, 32, 33, 34, 35, 36, 37, 38, 39, 40, 45, 61, 107, 109, 127, 521}, ...
            {'Backspace', 'Tab', 'Enter', 'Esc', 'Space', 'Page up', 'Page down', 'End', 'Home', 'Left', 'Up', 'Right', 'Down', '-', '=', '+', '-', 'Delete', '+'});
    end
    code = double(key{1});
    if isKey(names, code)
        str = names(code);
    elseif (code >= 112) && (code <= 123)
        str = sprintf('F%d', code - 111);
    elseif (code >= 96) && (code <= 105)
        str = sprintf('Num %d', code - 96);
    else
        str = char(code);
    end
    % Modifiers: see KeyEvent.m
    if bitand(key{2}, 1)
        str = ['Shift+' str];
    end
    if bitand(key{2}, 8)
        str = ['Alt+' str];
    end
    if bitand(key{2}, 2)
        str = ['Ctrl+' str];
    end
end


%% ===== MENU BAR =====
% The menus of gui_brainstorm.m
function items = Main(menuName) %#ok<DEFNU>
    import org.brainstorm.icon.*;
    Register([], 1);
    jMenu = javax.swing.JPopupMenu();
    switch (menuName)
        case 'File'
            AddItem(jMenu, 'New protocol', IconLoader.ICON_FOLDER_NEW, @(h,ev)gui_edit_protocol('create'));
            jSub = AddMenu(jMenu, 'Load protocol', IconLoader.ICON_FOLDER_OPEN);
                AddItem(jSub, 'Load from folder',       IconLoader.ICON_FOLDER_OPEN, @(h,ev)gui_edit_protocol('load'));
                AddItem(jSub, 'Load from zip file',     IconLoader.ICON_FOLDER_OPEN, @(h,ev)import_protocol());
                AddItem(jSub, 'Import subject from zip', IconLoader.ICON_SUBJECT_NEW, @(h,ev)import_subject());
                jSub.addSeparator();
                AddItem(jSub, 'Import BIDS dataset',    IconLoader.ICON_FOLDER_OPEN, @(h,ev)panel_process_select('ShowPanel', {}, 'process_import_bids'));
                jSub.addSeparator();
                AddItem(jSub, 'Change database folder', IconLoader.ICON_EXPLORER, @(h,ev)gui_brainstorm('ChangeDatabaseFolder'));
            jSub = AddMenu(jMenu, 'Export protocol', IconLoader.ICON_SAVE);
                AddItem(jSub, 'Copy raw files to database', IconLoader.ICON_RAW_DATA, @(h,ev)gui_brainstorm('MakeProtocolPortable'));
                AddItem(jSub, 'Export as zip file',         IconLoader.ICON_SAVE, @(h,ev)export_protocol());
            AddItem(jMenu, 'Rename protocol', IconLoader.ICON_EDIT, @(h,ev)db_rename_protocol());
            jSub = AddMenu(jMenu, 'Delete protocol', IconLoader.ICON_DELETE);
                AddItem(jSub, 'Remove all files',          IconLoader.ICON_DELETE, @(h,ev)db_delete_protocol(1, 1));
                AddItem(jSub, 'Only detach from database', IconLoader.ICON_DELETE, @(h,ev)db_delete_protocol(1, 0));
            jMenu.addSeparator();
            jItem = gui_component('MenuItem', jMenu, [], 'New subject', IconLoader.ICON_SUBJECT_NEW, [], @(h,ev)db_edit_subject());
            jItem.setEnabled(~bst_get('ReadOnly'));
            jMenu.addSeparator();
            AddItem(jMenu, 'Report viewer',        IconLoader.ICON_PROCESS, @(h,ev)bst_report('Open', 'current'));
            AddItem(jMenu, 'Reload last pipeline', IconLoader.ICON_RELOAD, @(h,ev)bst_report('Recall', 'current'));
            AddItem(jMenu, 'Edit preferences',     IconLoader.ICON_PROPERTIES, @(h,ev)bst_web_options());
            jMenu.addSeparator();
            jSub = AddMenu(jMenu, 'Digitize', IconLoader.ICON_CHANNEL);
                AddItem(jSub, 'Digitizer',  IconLoader.ICON_CHANNEL, @(h,ev)panel_digitize('Start'));
                AddItem(jSub, '3D scanner', IconLoader.ICON_SNAPSHOT, @(h,ev)panel_digitize('Start', '3DScanner'));
            AddItem(jMenu, 'Batch MRI fiducials', IconLoader.ICON_LOBE, @(h,ev)bst_batch_fiducials());
        case 'Colormaps'
            bst_colormaps('CreateAllMenus', jMenu, [], 1);
        case 'Update'
            jItem = gui_component('MenuItem', jMenu, [], 'Update Brainstorm', IconLoader.ICON_RELOAD);
            % The update replaces all the files of this program, and the official version does not include the web interface yet
            jItem.setEnabled(0);
            jItem.setToolTipText('Not possible from the web interface: update your copy of the source code');
            jMenu.addSeparator();
            jSub = AddMenu(jMenu, 'Reproducibility', IconLoader.ICON_PROCESS);
                AddItem(jSub, 'Export software environment', IconLoader.ICON_SAVE, @(h,ev)bst_plugin('Archive'));
        case 'Plugins'
            CreatePluginMenu(jMenu);
        case 'Help'
            AddItem(jMenu, 'Usage statistics', IconLoader.ICON_TS_DISPLAY, @(h,ev)bst_userstat());
            AddItem(jMenu, 'System info',      IconLoader.ICON_SCREEN1, @(h,ev)view_text(bst_systeminfo(), 'System info'));
            jMenu.addSeparator();
            AddItem(jMenu, 'License',          IconLoader.ICON_EDIT, @(h,ev)bst_web('ShowText', 'License', ReadLicense()));
            AddItem(jMenu, 'Release notes',    IconLoader.ICON_EDIT, @(h,ev)view_text({...
                bst_fullfile(bst_get('BrainstormDocDir'), 'updates.txt'), ...
                bst_fullfile(bst_get('BrainstormDocDir'), 'updates_2020.txt')}, 'Release notes', 1));
            jMenu.addSeparator();
            AddItem(jMenu, 'Workshop preparation', IconLoader.ICON_SCREEN1, @(h,ev)brainstorm('workshop'));
            jMenu.addSeparator();
            jSub = AddMenu(jMenu, 'Guidelines', IconLoader.ICON_FOLDER_OPEN);
                AddItem(jSub, 'Epileptogenicity maps', IconLoader.ICON_EDIT, @(h,ev)gui_brainstorm('ShowGuidelines', 'epileptogenicity'));
                jSub.addSeparator();
                AddItem(jSub, 'Close panel', IconLoader.ICON_EDIT, @(h,ev)gui_hide('Guidelines'));
        case 'Layout'
            % Same menu as ShowLayoutMenu in gui_brainstorm.m, without the screens: the page is only in one window of the web browser
            manager  = bst_get('Layout', 'WindowManager');
            jGroup   = javax.swing.ButtonGroup();
            managers = {'TileWindows',   'Tiled',     IconLoader.ICON_LAYOUT_TILE; ...
                        'WeightWindows', 'Weighted',  IconLoader.ICON_LAYOUT_WEIGHT; ...
                        'FullArea',      'Full area', IconLoader.ICON_LAYOUT_FULLAREA; ...
                        'None',          'None',      IconLoader.ICON_LAYOUT_NONE};
            for i = 1:size(managers, 1)
                jRadio = gui_component('RadioMenuItem', jMenu, [], managers{i,2}, {managers{i,3}, jGroup}, [], @(h,ev)bst_set('Layout', 'WindowManager', managers{i,1}));
                jRadio.setSelected(strcmp(manager, managers{i,1}) || ((i == 4) && ~ismember(manager, managers(:,1))));
            end
            jMenu.addSeparator();
            jSub   = AddMenu(jMenu, 'User setups', IconLoader.ICON_LAYOUT_CASCADE);
            setups = bst_get('Layout', 'UserSetups');
            for i = 1:length(setups)
                AddItem(jSub, setups(i).Name, IconLoader.ICON_LAYOUT_CASCADE, @(h,ev)gui_layout('LoadSetup', i));
            end
            if ~isempty(setups)
                jSub.addSeparator();
            end
            AddItem(jSub, 'New setup', IconLoader.ICON_SAVE, @(h,ev)gui_layout('CreateNewSetup'));
            if ~isempty(setups)
                jDelete = AddMenu(jSub, 'Delete setup', IconLoader.ICON_DELETE);
                for i = 1:length(setups)
                    AddItem(jDelete, setups(i).Name, IconLoader.ICON_DELETE, @(h,ev)gui_layout('DeleteSetup', i));
                end
            end
        otherwise
            error(['Unknown menu: ' menuName]);
    end
    items = Convert(jMenu);
end

function jSub = AddMenu(jMenu, text, icon)
    jSub = gui_component('Menu', jMenu, [], text, icon);
end

function AddItem(jMenu, text, icon, fcn)
    gui_component('MenuItem', jMenu, [], text, icon, [], fcn);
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
    GlobalData.Program.GUI.pluginMenus = prevMenus;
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
