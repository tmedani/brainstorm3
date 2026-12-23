function nErrors = test_menus(what, filter, answers)
% TEST_MENUS: Opens all the menus of the database explorer, of the menu bar or of the figures, and runs all their items.
%
% USAGE:  nErrors = test_menus('tree',    filter='', answers='cancel')   : Right-click menus of the database explorer
%         nErrors = test_menus('bar',     ...)                           : Menu bar
%         nErrors = test_menus('figures', ...)                           : Right-click menus of the figures
%         nErrors = test_menus('keys',    ...)                           : Keyboard shortcuts of the figures
%         nErrors = test_menus('panels',  ...)                           : Buttons, lists and menus of the panels
%         nErrors = test_menus('processes', ...)                         : Options of all the processes, in the pipeline editor
%
% INPUT:
%    - filter  : Regular expression, to run only some of the items: "type of node or of figure > menu > item"
%    - answers : 'cancel'  = closes all the questions and all the windows without any answer
%                'default' = accepts the default answer of all the questions, closes the windows
%
% Results: "ok", "msg" (Brainstorm explains to the user why this is not possible), or "FAIL" (error in a function).
% The items that take more than 5 seconds are tested only once, for the first node or figure that has them.
%
% Everything is done in the current protocol, without any browser: USE ONLY A COPY OF A DATABASE.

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

if (nargin < 2)
    filter = '';
end
if (nargin < 3) || isempty(answers)
    answers = 'cancel';
end
builtin('setappdata', groot, 'TestAnswers', answers);
builtin('setappdata', groot, 'TestWait', @CloseWindow);
warning('off', 'MATLAB:dispatcher:nameConflict');
addpath(fullfile(fileparts(mfilename('fullpath')), 'answers'));
global nErr nRun slowItems;
nErr = 0;
nRun = 0;
slowItems = {};
switch (what)
    case 'tree',    TestTree(filter);
    case 'bar',     TestBar(filter);
    case 'figures', TestFigures(filter);
    case 'keys',    TestKeys(filter);
    case 'panels',  TestPanels(filter);
    case 'processes', TestProcesses(filter);
end
fprintf('TOTAL  %s: %d items, %d errors\n', what, nRun, nErr);
nErrors = nErr;
end


%% ===== RUN AND CHECK =====
% All the errors are written in the command window by bst_error.m and bst_call.m
function isOk = Check(name, fcn)
    global nErr nRun nested;
    nRun = nRun + 1;
    t = tic;
    str = '';
    % Called while another item is tested: the result is displayed after
    isNested = ~isempty(nested);
    if ~isNested
        nested = {''};
    end
    try
        str = evalc('fcn()');
        % All the changes must be ready to send to the page
        str = [str, evalc('bst_web_draw(''Flush'');')];
    catch ME
        str = [str, '** Error: ', getReport(ME, 'extended', 'hyperlinks', 'off')];
    end
    str = regexprep(str, '<[^>]*>', '');
    iErr = regexp(str, 'Error in |Error using|Unrecognized|Not in the browser yet', 'once');
    iMsg = regexp(str, '\*\* Error', 'once');
    if isempty(iErr) && ~isempty(strfind(str, '** Call stack'))
        iErr = iMsg;
    end
    % Errors that Brainstorm generates to inform the user, or that are also in the desktop version
    known = {'No available FEM mesh file', 'Error connecting to', 'No variables in the base workspace', 'No scouts defined in the current atlas', ...
        'bst_userstat.m at 68', 'Installation aborted by user', 'GetSpikeSorterOptionFile \(line 156\)', ... % Without network, or without the plugin
        'panel_process_select>ShowPanel \(line 3414\)', ... % Variable "sInputsB" not defined, when a process with two lists of files is given
        'SelectHemispheres at 725', ...                     % View "[L/R, Int/Extern, Top/Bot]" of a figure without any surface
        'out_figure_timeseries.m at 188', ...               % Export to the database of a figure displayed with a montage
        'gui_figure_data.m at 158'};                        % Same
    if ~isempty(iErr) && ~isempty(regexp(str, strjoin(known, '|'), 'once'))
        iMsg = iErr;
        iErr = [];
    end
    msg  = regexp(str, 'BST> (Error|Warning|Information|[^\n]*): [^\n]*', 'match');
    isOk = isempty(iErr);
    if ~isOk
        nErr = nErr + 1;
        res = sprintf('FAIL   %s (%1.1fs)\n%s\n', name, toc(t), regexprep(str(iErr:min(end, iErr+900)), '(^|\n)', '$1       | '));
    elseif ~isempty(iMsg)
        res = sprintf('msg    %s (%1.1fs) %s\n', name, toc(t), strtrim(regexprep(str(iMsg+9:min(end, iMsg+200)), '\s+', ' ')));
    else
        res = sprintf('ok     %s (%1.1fs) %s\n', name, toc(t), strjoin(cellfun(@(c)strtrim(c(1:min(end,110))), msg(1:min(end,2)), 'UniformOutput', 0), ' / '));
    end
    if isNested
        nested{end+1} = res;
    else
        fprintf('%s', res, nested{:});
        nested = {};
    end
end

% A function waits for the end of a window: click on its main button, or close it
function CloseWindow(isDone)
    isDefault = strcmp(builtin('getappdata', groot, 'TestAnswers'), 'default');
    % Options of a process: use all the controls first
    title = builtin('getappdata', groot, 'TestProcess');
    if ~isempty(title)
        builtin('setappdata', groot, 'TestProcess', '');
        nComp = 1;
        iComp = 0;
        while (iComp < nComp) && ~isDone()
            iComp = iComp + 1;
            evalc('bst_web_draw(''Flush'')');
            comps = GetControls('ProcessOne');
            % The process and the buttons of the window stay
            isSkip = cellfun(@(c)isa(c.Parent, 'javax.swing.JToolBar') || (isa(c, 'javax.swing.JButton') && ismember(c.Text, {'Run', 'Cancel'})), comps);
            comps  = comps(~isSkip);
            nComp  = length(comps);
            if (iComp <= nComp)
                UseControl(title, comps{iComp});
            end
        end
        isDefault = false;
    end
    for i = 1:10
        if isDone()
            return;
        end
        bst_web_draw('Flush');
        s = bst_web_panel('GetAll');
        if isempty(s.windows)
            break;
        end
        id = s.windows{end};
        iWindow = find(cellfun(@(c)isequal(c.id, id), s.changed), 1);
        idButton = [];
        if isDefault && (i == 1) && ~isempty(iWindow)
            idButton = FindButton(s.changed{iWindow});
        end
        if ~isempty(idButton)
            bst_web_panel('Event', struct('id', idButton, 'type', 'click'));
        else
            fprintf('BST> window closed: %s\n', s.changed{iWindow}.title);
            bst_web_panel('Event', struct('id', id, 'type', 'close'));
        end
    end
    if ~isDone()
        error('The robot cannot close this window.');
    end
end

function id = FindButton(s)
    id = [];
    if strcmp(s.kind, 'JButton') && isfield(s, 'text') && ismember(s.text, {'OK', 'Run', 'Save', 'Apply', 'Yes', 'Close'})
        id = s.id;
        fprintf('BST> window: click on %s\n', s.text);
    elseif isfield(s, 'children')
        for i = 1:length(s.children)
            id = FindButton(s.children{i});
            if ~isempty(id)
                return;
            end
        end
    end
end

function CloseAll()
    global GlobalData;
    % Without this, "Cancel" in the question "Save modifications?" keeps the file open
    for iDS = 1:length(GlobalData.DataSet)
        GlobalData.DataSet(iDS).Measures.isModified = 0;
    end
    evalc('bst_memory(''UnloadAll'', ''Forced'')');
    delete(findall(0, 'Type', 'figure'));
    s = bst_web_panel('GetAll');
    for i = 1:length(s.windows)
        bst_web_panel('Event', struct('id', s.windows{i}, 'type', 'close'));
    end
    evalc('bst_web_draw(''Flush'')');
end

% All the items of a menu: {path, id}
function list = GetItems(items, path)
    list = {};
    for i = 1:length(items)
        item = items{i};
        if ~isfield(item, 'text') || ~isfield(item, 'id') && ~isfield(item, 'items')
            continue;
        end
        name = [path, ' > ', strtrim(regexprep(item.text, '<[^>]*>', ''))];
        if isfield(item, 'items')
            list = [list, GetItems(item.items, name)]; %#ok<AGROW>
        elseif strcmp(item.kind, 'menu')
            list = [list, GetItems(bst_web_menu('Open', item.id), name)]; %#ok<AGROW>
        elseif strcmp(item.kind, 'spinner')
            list = [list, {{name, item.id, item.value + item.step}}]; %#ok<AGROW>
        elseif item.enabled && isempty(regexp(name, '_\d{6}V$', 'once')) && isempty(regexp(name, 'Colormap > (Sequential > (?!hot$)|Diverging > (?!rbw$)|Rainbow > (?!jet$))', 'once'))
            % Only a few of the colormaps, and no computation on the surfaces with more than 100000 vertices
            list = [list, {{name, item.id, []}}]; %#ok<AGROW>
        end
    end
end

% INPUT: getMenu() returns the items of the menu
function RunMenu(title, getMenu, getReady, filter)
    global slowItems;
    names = {};
    for i = 1:2000
        getReady();
        items = {};
        if (i == 1) && ~Check([title, ' (menu)'], @()GetList())
            return;
        elseif (i > 1)
            evalc('GetList()');
        end
        % Next item that was not tested yet
        iNext = [];
        for k = 1:length(items)
            if ~ismember(items{k}{1}, names)
                iNext = k;
                names{end+1} = items{k}{1}; %#ok<AGROW>
                % The number of files changes after each projection of sources
                itemName = regexprep(items{k}{1}(length(title)+1:end), '\(\d+\)', '(#)');
                if ismember(itemName, slowItems)
                    continue;
                elseif isempty(filter) || ~isempty(regexp(items{k}{1}, filter, 'once'))
                    break;
                end
                iNext = [];
            end
        end
        if isempty(iNext)
            return;
        end
        t = tic;
        Check(items{iNext}{1}, @()bst_web_menu('Run', items{iNext}{2:3}));
        if (toc(t) > 5)
            slowItems{end+1} = itemName; %#ok<AGROW>
        end
        CloseAll();
    end

    function GetList()
        items = GetItems(getMenu(), title);
    end
end


%% ===== DATABASE EXPLORER =====
function TestTree(filter)
    done = {};
    for mode = {'Subjects', 'StudiesSubj', 'StudiesCond'}
        panel_protocols('SetExplorationMode', mode{1});
        nodes = GetNodes();
        for i = 1:length(nodes)
            % One node of each type
            name = [mode{1}, ': ', nodes(i).type, ' ', regexprep(nodes(i).text, '\d+', '#')];
            if ismember(name, done)
                continue;
            end
            done{end+1} = name; %#ok<AGROW>
            key  = nodes(i).key;
            if ~isempty(filter) && (filter(1) == '^') && isempty(regexp(name, strtrim(strtok(filter, '>')), 'once'))
                continue;
            end
            RunMenu(name, @()bst_web_menu('Tree', {FindNode(key)}), @()panel_protocols('SetExplorationMode', mode{1}), filter);
            CloseAll();
            Check([name, ' (double-click)'], @()bst_web_tree('Open', FindNode(key)));
            CloseAll();
        end
    end
end

% List of all the nodes, after opening all of them
function nodes = GetNodes()
    while true
        tree = bst_web_tree('Get');
        if isempty(tree.lazy)
            break;
        end
        bst_web_tree('Expand', tree.ids{tree.lazy(1) + 1});
    end
    nodes = repmat(struct('id', '', 'key', '', 'type', '', 'text', ''), 1, length(tree.ids));
    for i = 1:length(nodes)
        nodes(i).id   = tree.ids{i};
        nodes(i).type = tree.types{i};
        nodes(i).text = regexprep(tree.names{i}, '<[^>]*>', '');
        nodes(i).key  = [tree.types{i}, ' ', tree.files{i}, ' ', nodes(i).text];
    end
end

function id = FindNode(key)
    nodes = GetNodes();
    iNode = find(strcmp({nodes.key}, key), 1);
    if isempty(iNode)
        error('This node does not exist anymore: %s', key);
    end
    id = nodes(iNode).id;
end


%% ===== MENU BAR =====
function TestBar(filter)
    for name = {'File', 'Colormaps', 'Update', 'Plugins', 'Help'}
        RunMenu(name{1}, @()bst_web_menu('Main', name{1}), @()[], filter);
    end
end


%% ===== FIGURES =====
function TestFigures(filter)
    list = GetFigures();
    for i = 1:size(list, 1)
        if isempty(filter) || (filter(1) ~= '^') || ~isempty(regexp(list{i,1}, strtrim(strtok(filter, '>')), 'once'))
            RunMenu(list{i,1}, @()RightClick(list{i,1}), @()OpenFigure(list{i,2}), filter);
            CloseAll();
        end
    end
end

function OpenFigure(cmd)
    evalc('eval(cmd)');
    evalc('bst_web_draw(''Flush'')');
end

% Same events as in the page. The menu is kept by the function answers/gui_popup.m
function items = RightClick(name)
    hFig = findall(0, 'Type', 'figure');
    hFig = hFig(1);
    pos  = get(hFig, 'Position');
    hAxes = findobj(hFig, 'Type', 'axes');
    p = struct('id', hFig, 'type', 'down', 'x', pos(3) / 3, 'y', pos(4) / 2, 'button', 3, 'clicks', 1, 'modifiers', {{}}, 'axes', hAxes(1), 'object', hFig);
    setappdata(groot, 'TestPopup', []);
    bst_web_draw('Event', p);
    p.type = 'up';
    bst_web_draw('Event', p);
    items = getappdata(groot, 'TestPopup');
    if isempty(items)
        error('No menu for this figure: %s', name);
    end
end

function TestKeys(filter)
    list = GetFigures();
    keys = [{'leftarrow', 'rightarrow', 'uparrow', 'downarrow', 'pageup', 'pagedown', 'home', 'end', 'return', 'escape', 'delete', 'add', 'subtract', 'equal', 'hyphen', 'multiply', 'space', ...
        'f1', 'f2', 'f3', 'f4', 'f6', 'f7', 'f8', 'f9'}, num2cell('0':'9'), num2cell('a':'z')];
    for i = 1:size(list, 1)
        for modif = {{}, {'shift'}, {'control'}, {'alt'}}
            for key = keys
                name = [list{i,1}, ' > ', strjoin([modif{1}, key], '+')];
                if ~isempty(filter) && isempty(regexp(name, filter, 'once'))
                    continue;
                end
                hFig = findall(0, 'Type', 'figure');
                if isempty(hFig) || ~isequal(getappdata(groot, 'TestFigure'), i)
                    CloseAll();
                    OpenFigure(list{i,2});
                    setappdata(groot, 'TestFigure', i);
                    hFig = findall(0, 'Type', 'figure');
                end
                character = '';
                if (length(key{1}) == 1)
                    character = key{1};
                end
                Check(name, @()bst_web_draw('Event', struct('id', hFig(1), 'type', 'key', 'key', key{1}, 'character', character, 'modifiers', modif)));
            end
        end
        CloseAll();
    end
end


%% ===== PANELS =====
% Uses all the controls of all the panels, for each type of figure
function TestPanels(filter)
    list = GetFigures();
    for i = 1:size(list, 1)
        for panel = {'Record', 'Filter', 'Surface', 'Scout', 'Cluster', 'Coordinates', 'Dipinfo', 'iEEG', 'Spikes', 'Display', 'FreqPanel'}
            title = [list{i,1}, ' > ', panel{1}];
            if ~isempty(filter) && (filter(1) == '^') && isempty(regexp(title, filter, 'once'))
                continue;
            end
            nComp = 1;
            iComp = 0;
            while (iComp < nComp)
                iComp = iComp + 1;
                CloseAll();
                OpenFigure(list{i,2});
                evalc('gui_brainstorm(''ShowToolTab'', panel{1})');
                evalc('bst_web_draw(''Flush'')');
                comps = GetControls(panel{1});
                nComp = length(comps);
                if (iComp > nComp)
                    break;
                end
                UseControl(title, comps{iComp});
            end
        end
    end
end

function list = GetControls(panelName)
    list = {};
    bstPanel = bst_get('Panel', panelName);
    if ~isempty(bstPanel)
        Add(get(bstPanel, 'jHandle'));
    end
    function Add(jComp)
        if ~jComp.Visible
            return;
        end
        if (jComp.WebId > 0) && jComp.Enabled && isa(jComp, 'javax.swing.JComponent') && ~isempty(fieldnames(jComp.Callbacks)) || isa(jComp, 'javax.swing.JMenu')
            list{end+1} = jComp;
        end
        if ~isa(jComp, 'javax.swing.JMenu')
            cellfun(@Add, jComp.Items);
        end
    end
end

function UseControl(title, jComp)
    names = strsplit(builtin('class', jComp), '.');
    text  = [names{end}, ' "', jComp.Text, '" ', regexprep(jComp.ToolTip, '<[^>]*>|\n', ' ')];
    if ~isempty(jComp.Icon) && isempty(jComp.Text)
        [tmp, text] = fileparts(jComp.Icon.FileName); %#ok<ASGLU>
    end
    title = [title, ' > ', text(1:min(end,70))];
    p = struct('id', jComp.WebId, 'type', 'change');
    switch (names{end})
        case {'JButton', 'JToggleButton', 'JCheckBox', 'JRadioButton'}
            p.type = 'click';
        case 'JTextField'
            p.value = jComp.Text;
            p.type  = 'enter';
        case 'JSlider'
            p.value = min(jComp.Maximum, jComp.Value + 1);
        case 'JSpinner'
            p.value = jComp.Model.Value + jComp.Model.Step;
        case 'JComboBox'
            p.value = max(0, length(jComp.Values) - 1);
        case {'JList', 'BstClusterList'}
            p.value = 0;
        case 'JMenu'
            RunPanelMenu(title, jComp.WebId);
            return;
        otherwise
            p.type      = 'mouse';
            p.button    = 1;
            p.clicks    = 1;
            p.x         = 5;
            p.y         = 5;
            p.modifiers = 0;
    end
    Check(title, @()bst_web_panel('Event', p));
end

function RunPanelMenu(title, id)
    items = {};
    Check([title, ' (menu)'], @()GetList());
    for i = 1:length(items)
        evalc('GetList()');
        if (i <= length(items))
            Check(items{i}{1}, @()bst_web_menu('Run', items{i}{2:3}));
            evalc('bst_web_draw(''Flush'')');
        end
    end
    function GetList()
        items = GetItems(bst_web_panel('Menu', id), title);
    end
end


%% ===== PROCESSES =====
% Opens the pipeline editor with each process, uses all its options, then closes the window
% appdata TestFiles: structure with one or two files for each type of input ('data', 'raw', 'results', 'timefreq', 'matrix')
function TestProcesses(filter)
    global GlobalData;
    files = builtin('getappdata', groot, 'TestFiles');
    panel_process_select('ParseProcessFolder');
    for sProcess = GlobalData.Processes.All
        name = func2str(sProcess.Function);
        if (sProcess.Index == 0) || (~isempty(filter) && isempty(regexp(name, filter, 'once')))
            continue;
        end
        types = intersect(sProcess.InputTypes, fieldnames(files), 'stable');
        if isempty(types)
            types = {''};
        end
        for type = types(:)'
            input = {};
            if ~isempty(type{1})
                input = files.(type{1});
                if (sProcess.nInputs == 2)
                    input = {input, input};
                end
            end
            title = [name, ' ', type{1}];
            builtin('setappdata', groot, 'TestProcess', title);
            Check([title, ' (open)'], @()panel_process_select('ShowPanel', input, name));
            CloseAll();
        end
    end
    builtin('setappdata', groot, 'TestProcess', '');
end


%% ===== LIST OF FIGURES =====
% One figure of each type, with the files of the current protocol
function list = GetFigures()
    list = getappdata(groot, 'TestFigures');
    if isempty(list)
        error('Define the list of figures first: setappdata(groot, ''TestFigures'', {name, command; ...})');
    end
end
