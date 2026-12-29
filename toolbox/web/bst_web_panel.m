function varargout = bst_web_panel(varargin)
% BST_WEB_PANEL: Send the panels and the windows of Brainstorm to the web browser, and run their callbacks.
%
% USAGE:  id = bst_web_panel('Attach', jComp)             : Display a component in the browser
%         s  = bst_web_panel('Collect')                   : Changes since the last time, [] if there are none
%         s  = bst_web_panel('GetAll')                    : Everything, for a new page
%         bst_web_panel('Event', p)                       : The user clicked on a control, or changed its value
%         bst_web_panel('Window', jFrame)                 : A window was opened or closed
%         bst_web_panel('Popup', jPopup, jParent)         : Open a menu
%         items = bst_web_panel('Menu', id)               : Items of a menu of a panel
%         bst_web_panel('Dirty', jComp)                   : This component was modified
%         bst_web_panel('Fire', jObj, callbackName, sEvent) : Run a callback at the end of the current command
%         bst_web_panel('RunQueue')                       : Run these callbacks
%
% The panels are created by the functions of Brainstorm (CreatePanel), with the classes of web/nojava.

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


%% ===== STATE =====
% Components{id}  : Components known by the browser
% Changed         : Components modified since the last time
% Roots           : Identifiers of the panels of the main window: {'time', 'freq', 'tools'...}
% Windows         : Windows that are visible
% Queue           : Callbacks to run at the end of the current command
function s = State()
    persistent sState;
    if isempty(sState)
        sState = containers.Map('KeyType', 'char', 'ValueType', 'any');
        sState('Components')     = {};
        sState('Changed')        = {};
        sState('Roots')          = struct();
        sState('Windows')        = {};
        sState('isNewWindow')    = false;
        sState('Queue')          = cell(0, 3);
        sState('Focus')          = 0;
        sState('MouseIndex')     = -1;
        sState('Time')           = struct();
    end
    s = sState;
end


%% ===== ROOTS =====
% Panels of the main window
function SetRoot(name, jComp) %#ok<DEFNU>
    s = State();
    roots = s('Roots');
    roots.(name) = jComp;
    s('Roots') = roots;
    s('isNewWindow') = true;
end


%% ===== ATTACH =====
% Give an identifier to a component. It will be sent with all its children.
function id = Attach(jComp)
    if (jComp.WebId == 0)
        s = State();
        list = s('Components');
        list{end+1} = jComp;
        s('Components') = list;
        jComp.WebId = length(list);
        jComp.WebChildren = true;
        jComp.WebChanged  = true;
        Dirty(jComp);
    end
    id = jComp.WebId;
end

function Dirty(jComp)
    s = State();
    list = s('Changed');
    list{end+1} = jComp;
    s('Changed') = list;
end


%% ===== COLLECT CHANGES =====
function s = Collect() %#ok<DEFNU>
    sState = State();
    s = [];
    % Panels of the main window, windows
    if sState('isNewWindow')
        sState('isNewWindow') = false;
        s = GetWindows();
    end
    % The conversion of a component adds its children to the list: they are included in it
    changed = {};
    while ~isempty(sState('Changed'))
        list = sState('Changed');
        sState('Changed') = {};
        for i = 1:length(list)
            jComp = list{i};
            if ~jComp.WebChanged
                continue;
            end
            changed{end+1} = Convert(jComp, jComp.WebChildren); %#ok<AGROW>
        end
    end
    if ~isempty(changed)
        s.changed = changed;
        % The page keeps the newer values of the user
        s.time = sState('Time');
    end
end

function s = GetWindows()
    sState = State();
    s.roots = struct();
    roots = sState('Roots');
    for name = fieldnames(roots)'
        s.roots.(name{1}) = Attach(roots.(name{1}));
    end
    s.windows = cellfun(@Attach, sState('Windows'), 'UniformOutput', 0);
end


%% ===== GET ALL =====
function s = GetAll() %#ok<DEFNU>
    s = GetWindows();
    sState = State();
    s.changed = {};
    % Figures: panels included in the figures
    list = sState('Components');
    for i = 1:length(list)
        jComp = list{i};
        % Control of a window that was closed
        if isempty(jComp) || ~isvalid(jComp)
            continue;
        end
        if (isempty(jComp.Parent) || ~isvalid(jComp.Parent) || (jComp.Parent.WebId == 0)) && ~jComp.WebChanged
            s.changed{end+1} = Convert(jComp, true, true);
        end
    end
end


%% ===== CONVERT COMPONENT =====
% With only the properties that do not have the default value
function s = Convert(jComp, isChildren, isCopy)
    if (nargin < 3) || ~isCopy
        jComp.WebChanged  = false;
        jComp.WebChildren = false;
        isCopy = false;
    end
    names = strsplit(builtin('class', jComp), '.');
    kind  = names{end};
    s = struct('id', jComp.WebId, 'kind', kind);
    if ~isempty(jComp.Text),    s.text    = jComp.Text;    end
    if ~isempty(jComp.ToolTip), s.tooltip = jComp.ToolTip; end
    if ~jComp.Enabled,          s.enabled = false;         end
    if ~jComp.Visible,          s.visible = false;         end
    if jComp.Selected,          s.selected = true;         end
    if isa(jComp.Icon, 'javax.swing.ImageIcon')
        [tmp, s.icon] = fileparts(jComp.Icon.FileName); %#ok<ASGLU>
    end
    if ~isempty(jComp.Color),      s.color = GetColor(jComp.Color);           end
    if ~isempty(jComp.Background) && jComp.Opaque, s.background = GetColor(jComp.Background); end
    if ~isempty(jComp.HAlign) && (jComp.HAlign ~= 2), s.align = jComp.HAlign; end
    if ~isempty(jComp.Size),       s.size  = {jComp.Size.width, jComp.Size.height}; end
    if ~isempty(jComp.MaxSize),    s.maxSize = {jComp.MaxSize.width, jComp.MaxSize.height}; end
    if ~isempty(jComp.Font) && (jComp.Font.Style == 1), s.bold = true; end
    if isa(jComp.Border, 'javax.swing.border.Border')
        s.border = struct('type', jComp.Border.Type, 'title', jComp.Border.Title, 'insets', jComp.Border.Insets);
        if ~isempty(jComp.Border.TitleColor), s.border.titleColor = GetColor(jComp.Border.TitleColor); end
        if ~isempty(jComp.Border.Color),      s.border.color      = GetColor(jComp.Border.Color);      end
    end
    % Events that have a callback
    callbacks = fieldnames(jComp.Callbacks);
    if ~isempty(callbacks)
        isUsed = cellfun(@(c)~isempty(jComp.Callbacks.(c)), callbacks);
        s.on = strrep(callbacks(isUsed), 'Callback', '');
    end
    % Properties of each type of control
    switch (kind)
        case {'JTextField', 'JTextArea', 'JEditorPane'}
            s.editable = jComp.Editable;
            s.columns  = double(jComp.Columns);
            if ~strcmp(kind, 'JTextField')
                s.rows = double(jComp.Rows);
            elseif ~isempty(jComp.Placeholder)
                s.placeholder = jComp.Placeholder;
            end
            if strcmp(kind, 'JEditorPane')
                s.isHtml = strcmp(jComp.ContentType, 'text/html');
            end
        case 'JSpinner'
            s.value = jComp.Model.Value;
            if ~isinf(jComp.Model.Minimum), s.min = jComp.Model.Minimum; end
            if ~isinf(jComp.Model.Maximum), s.max = jComp.Model.Maximum; end
            s.step = jComp.Model.Step;
        case 'JSlider'
            s.value = jComp.Value;
            s.min   = jComp.Minimum;
            s.max   = jComp.Maximum;
            s.isVertical = (jComp.Orientation == 1);
            s.isInverted = jComp.Inverted;
            s.isTicks    = jComp.IsTicks;
            s.tick       = double(jComp.MajorTick);
        case 'JComboBox'
            s.values   = cellfun(@GetItem, jComp.Values, 'UniformOutput', 0);
            s.index    = jComp.iCurrent;
            s.editable = jComp.Editable;
            if ischar(jComp.Edited)
                s.edited = char(jComp.Edited);
            end
        case {'JList', 'BstClusterList'}
            s.kind   = 'JList';
            s.values = cellfun(@GetItem, jComp.Model.Values, 'UniformOutput', 0);
            s.index  = num2cell(jComp.iSelected);
            s.isMultiple = (jComp.SelectionMode ~= 0);
            s.isWrap     = (jComp.Orientation > 10);
            s.reveal     = jComp.Reveal;
            if ~isCopy
                jComp.Reveal = -1;
            end
            if ~isempty(jComp.Renderer)
                names = strsplit(builtin('class', jComp.Renderer), '.');
                s.renderer = names{end};
                % List of check boxes: 0=not selected, 1=selected, 2=always selected
                if strcmp(s.renderer, 'BstCheckListRenderer')
                    for i = 1:length(s.values)
                        s.values{i}.check = double(jComp.Model.Values{i}.getUserData());
                    end
                end
            end
        case 'JTable'
            s = GetTable(jComp, s, isCopy);
        case 'BstTree'
            nodes   = jComp.Root.Children;
            s.nodes = cell(1, length(nodes));
            for i = 1:length(nodes)
                s.nodes{i} = struct('type', nodes{i}.Type, 'name', nodes{i}.Comment, 'file', nodes{i}.FileName, 'isBad', nodes{i}.Modifier == 1);
            end
            s.index = num2cell(find(cellfun(@(c)any(c == jComp.SelNodes), nodes)) - 1);
        case 'JTabbedPane'
            s.titles = jComp.Titles;
            s.isBottom = (jComp.Placement == 3);
            if any(~cellfun(@isempty, jComp.Colors))
                s.colors = repmat({{}}, 1, length(jComp.Colors));
                for i = find(~cellfun(@isempty, jComp.Colors))
                    s.colors{i} = num2cell(GetColor(jComp.Colors{i}));
                end
            end
            s.index  = jComp.iCurrent;
            s.icons  = cell(1, length(jComp.Icons));
            for i = 1:length(jComp.Icons)
                s.icons{i} = '';
                if isa(jComp.Icons{i}, 'javax.swing.ImageIcon')
                    [tmp, s.icons{i}] = fileparts(jComp.Icons{i}.FileName); %#ok<ASGLU>
                end
            end
        case 'JToolBar'
            s.isVertical = (jComp.Orientation == 1);
        case 'JSplitPane'
            s.isVertical = (jComp.Orientation == 0);
            s.weight     = jComp.Weight;
        case 'JProgressBar'
            s.value = jComp.Value;
            s.min   = jComp.Minimum;
            s.max   = jComp.Maximum;
            s.isIndeterminate = jComp.Indeterminate;
        case 'JScrollPane'
            s.isHorizontal = (jComp.HPolicy ~= 31);
            s.isVertical   = (jComp.VPolicy ~= 21);
        case {'JFrame', 'JDialog'}
            s.title   = jComp.Title;
            s.isModal = jComp.IsModal;
        case 'Box'
            s.isGlue = jComp.Glue;
    end
    % Position of the children
    if ~isempty(jComp.Layout)
        s.layout = GetLayout(jComp.Layout);
    end
    % Children. The items of a menu are read only when it is opened
    if isChildren && ~strcmp(kind, 'JMenu')
        s.children = cell(1, length(jComp.Items));
        for i = 1:length(jComp.Items)
            jChild = jComp.Items{i};
            isNew  = (jChild.WebId == 0);
            if isNew
                list = State();
                components = list('Components');
                components{end+1} = jChild; %#ok<AGROW>
                list('Components') = components;
                jChild.WebId = length(components);
            end
            sChild = Convert(jChild, true, isCopy && ~isNew);
            if (i <= length(jComp.Constraints)) && ~isempty(jComp.Constraints{i})
                sChild.position = GetConstraint(jComp.Constraints{i});
            end
            s.children{i} = sChild;
        end
        if isa(jComp, 'javax.swing.JFrame') && ~isempty(jComp.MenuBar)
            Attach(jComp.MenuBar);
            s.menuBar = Convert(jComp.MenuBar, true, isCopy);
        end
    end
end

function color = GetColor(jColor)
    color = round(255 * jColor.RGB(1:3));
end

function s = GetItem(item)
    if isa(item, 'org.brainstorm.list.BstListItem')
        s = struct('text', item.Text, 'type', item.Type);
        if ~isempty(item.Comment)
            s.comment = item.Comment;
        end
        if ~isempty(item.RGB)
            s.color = round(255 * item.RGB);
        end
    elseif isnumeric(item)
        s = struct('text', num2str(item));
    else
        s = struct('text', char(item));
    end
end

function s = GetTable(jTable, s, isCopy)
    nCol = jTable.getColumnCount();
    s.columns = cell(1, nCol);
    for i = 1:nCol
        jCol = jTable.Columns{i};
        col  = struct('title', jCol.Title, 'width', double(jCol.Width), 'editor', 'text');
        switch builtin('class', jCol.Editor)
            case 'org.brainstorm.table.BooleanCellEditor',   col.editor = 'check';
            case 'org.brainstorm.table.IntegerCellEditor',   col.editor = 'integer';
            case 'org.brainstorm.table.DisabledCellEditor',  col.editor = 'none';
            case 'org.brainstorm.table.ArrayCellEditor',     col.editor = 'array';
            case 'javax.swing.DefaultCellEditor'
                if isa(jCol.Editor.Component, 'javax.swing.JComboBox')
                    col.editor = 'list';
                    col.values = cellfun(@char, jCol.Editor.Component.Values, 'UniformOutput', 0);
                end
        end
        if ~isempty(jTable.Model.IsEditable) && ~jTable.Model.IsEditable(i)
            col.editor = 'none';
        end
        if isa(jCol.Renderer, 'org.brainstorm.table.BooleanCellRenderer')
            col.isCheck = true;
        end
        s.columns{i} = col;
    end
    data = jTable.Model.Data;
    s.rows = cell(1, size(data, 1));
    for i = 1:size(data, 1)
        s.rows{i} = cellfun(@GetCell, data(i,:), 'UniformOutput', 0);
    end
    s.index  = num2cell(jTable.iSelected);
    s.reveal = jTable.Reveal;
    if ~isCopy
        jTable.Reveal = -1;
    end
end

function value = GetCell(value)
    if islogical(value) && isscalar(value)
        return;
    elseif isnumeric(value) || islogical(value)
        if isempty(value)
            value = '';
        elseif isscalar(value)
            value = num2str(double(value), 6);
        else
            value = ['[' strtrim(regexprep(sprintf('%g; ', value), '; $', '')) ']'];
        end
    elseif isobject(value) && ismethod(value, 'getText')
        value = value.getText();
    else
        value = char(value);
    end
end

function s = GetLayout(layout)
    names = strsplit(builtin('class', layout), '.');
    s = struct('type', names{end});
    switch (s.type)
        case 'RiverLayout'
            s.gaps = {layout.Hgap, layout.Vgap};
            if ~isempty(layout.Insets)
                s.insets = {layout.Insets.top, layout.Insets.left, layout.Insets.bottom, layout.Insets.right};
            end
        case 'BoxLayout'
            s.isVertical = ismember(layout.Axis, [1 3]);
        case 'GridLayout'
            s.rows = layout.Rows;
            s.cols = layout.Cols;
        case 'CardLayout'
            s.current = layout.Current;
        case 'BorderLayout'
            s.gaps = num2cell(layout.Gaps);
    end
end

function s = GetConstraint(c)
    if ischar(c)
        s = c;
    elseif isa(c, 'java.awt.GridBagConstraints')
        s = struct('x', c.gridx, 'y', c.gridy, 'width', c.gridwidth, 'height', c.gridheight, 'weightx', c.weightx, 'weighty', c.weighty, 'fill', c.fill, 'anchor', c.anchor);
        if ~isempty(c.insets)
            s.insets = {c.insets.top, c.insets.left, c.insets.bottom, c.insets.right};
        end
    else
        s = [];
    end
end


%% ===== WINDOWS =====
function Window(jFrame) %#ok<DEFNU>
    % Main window of Brainstorm, hidden and shown again by the reports: it is the page, not a window in the page
    if isequal(jFrame, bst_get('BstFrame'))
        return;
    end
    s = State();
    list = s('Windows');
    iFrame = find(cellfun(@(c)(c == jFrame), list));
    if jFrame.Visible
        if isempty(iFrame)
            s('Windows') = [list, {jFrame}];
        else
            % To the front
            s('Windows') = [list([1:iFrame-1, iFrame+1:end]), {jFrame}];
        end
        s('isNewWindow') = true;
        % A modal window blocks the function that opens it, not the callbacks
        if jFrame.IsModal && isempty(iFrame)
            bst_web('Wait', @()~isvalid(jFrame) || ~jFrame.Visible);
        end
    elseif ~isempty(iFrame)
        list(iFrame) = [];
        s('Windows') = list;
        s('isNewWindow') = true;
        Release(jFrame);
    end
end

% The browser forgets this component
function Release(jComp)
    s = State();
    list = s('Components');
    Forget(jComp);
    s('Components') = list;

    function Forget(jComp)
        if (jComp.WebId > 0)
            list{jComp.WebId} = javax.swing.JLabel.empty();
            jComp.WebId = 0;
        end
        for i = 1:length(jComp.Items)
            Forget(jComp.Items{i});
        end
    end
end


%% ===== POPUP MENU =====
function Popup(jPopup, jParent) %#ok<DEFNU>
    items = bst_web_menu('Popup', jPopup);
    if isempty(items)
        return;
    end
    sEvent = struct('items', {items});
    % Below a button, or at the position of the mouse
    if (nargin >= 2) && isa(jParent, 'javax.swing.JComponent') && (jParent.WebId > 0) && isa(jParent, 'javax.swing.AbstractButton')
        sEvent.component = jParent.WebId;
    end
    bst_web_draw('Flush');
    bst_web('Send', 'popup', sEvent);
end


%% ===== OPEN MENU =====
% Items of a menu of a panel or of a window
function items = Menu(id) %#ok<DEFNU>
    s = State();
    list = s('Components');
    items = {};
    if (id >= 1) && (id <= length(list)) && isa(list{id}, 'javax.swing.JMenu') && list{id}.Enabled
        RunCallback(list{id}, 'MenuSelectedCallback', []);
        items = bst_web_menu('Popup', list{id});
    end
end


%% ===== CALLBACKS =====
function Fire(jObj, callbackName, sEvent) %#ok<DEFNU>
    if (nargin < 3)
        sEvent = [];
    end
    s = State();
    queue = s('Queue');
    % Only once
    for i = 1:size(queue, 1)
        if strcmp(queue{i,2}, callbackName) && isequal(queue{i,1}, jObj)
            queue(i,:) = [];
            break;
        end
    end
    queue(end+1,:) = {jObj, callbackName, sEvent};
    s('Queue') = queue;
end

function RunQueue()
    s = State();
    for i = 1:100
        queue = s('Queue');
        if isempty(queue)
            return;
        end
        s('Queue') = queue(2:end,:);
        RunCallback(queue{1,:});
    end
    s('Queue') = cell(0, 3);
end

function RunCallback(jObj, callbackName, sEvent)
    fcn = java_getcb(jObj, callbackName);
    if isempty(fcn)
        return;
    end
    args = {};
    if iscell(fcn)
        args = fcn(2:end);
        fcn  = fcn{1};
    end
    bst_call(fcn, jObj, java.awt.event.ActionEvent(jObj, sEvent), args{:});
end


%% ===== FOCUS, MOUSE =====
function res = HasFocus(jComp) %#ok<DEFNU>
    s = State();
    res = (jComp.WebId > 0) && isequal(s('Focus'), jComp.WebId);
end

function i = MouseIndex() %#ok<DEFNU>
    s = State();
    i = s('MouseIndex');
end


%% ===== EVENT =====
% INPUT:
%    - p.id        : Identifier of the control
%    - p.type      : 'click', 'change', 'enter', 'typed', 'blur', 'mouse', 'key', 'link', 'drop', 'close'
%    - p.ids       : Files of the database explorer dropped in a list
%    - p.url       : Address of the link
%    - p.value     : New value of the control
%    - p.isMoving  : The user did not release the mouse yet
%    - p.time      : Time of the action in the page
%    - p.page      : Name of the page
function Event(p) %#ok<DEFNU>
    s = State();
    if isfield(p, 'time')
        % One time for each page: an action of a page does not confirm the ones of another page
        times = s('Time');
        page  = 'page';
        if isfield(p, 'page') && isvarname(p.page)
            page = p.page;
        end
        times = KeepRecent(times, page, double(p.time));
        s('Time') = times;
    end
    list = s('Components');
    if (p.id < 1) || (p.id > length(list)) || isempty(list{p.id}) || (list{p.id}.WebId ~= p.id)
        % The window was just closed
        return;
    end
    jComp = list{p.id};
    if ~jComp.Enabled && ~strcmp(p.type, 'close')
        % The page shows the new value already
        jComp.touch();
        return;
    end
    isMoving = isfield(p, 'isMoving') && p.isMoving;
    if ~strcmp(p.type, 'blur')
        s('Focus') = p.id;
    end
    if isfield(p, 'index')
        s('MouseIndex') = p.index;
    end
    % New value
    if isfield(p, 'value')
        SetValue(jComp, p.value, isMoving);
    end
    switch (p.type)
        case 'click'
            if isa(jComp, 'javax.swing.JRadioButton')
                jComp.setSelected(1);
            elseif isa(jComp, 'javax.swing.JToggleButton') || isa(jComp, 'javax.swing.JCheckBox')
                jComp.setSelected(~jComp.Selected);
            end
            RunQueue();
            RunCallback(jComp, 'ActionPerformedCallback', []);
            RunCallback(jComp, 'MouseClickedCallback', struct('Button', 1));
        case 'change'
            if ~isMoving
                RunQueue();
                RunCallback(jComp, 'MouseReleasedCallback', struct('Button', 1));
            end
        case 'enter'
            % The other pages do not have this text
            jComp.touch();
            RunCallback(jComp, 'KeyTypedCallback', struct('KeyChar', char(10), 'KeyCode', 10));
            RunCallback(jComp, 'KeyPressedCallback', struct('KeyChar', char(10), 'KeyCode', 10));
            RunCallback(jComp, 'ActionPerformedCallback', []);
        case 'typed'
            % Text modified, before the end of the edition
            ev = struct('KeyChar', p.character, 'KeyCode', 0);
            RunCallback(jComp, 'KeyTypedCallback', ev);
            RunCallback(jComp, 'KeyReleasedCallback', ev);
        case 'blur'
            jComp.touch();
            s('Focus') = 0;
            RunCallback(jComp, 'FocusLostCallback', []);
        case 'mouse'
            ev = struct('Button', p.button, 'ClickCount', p.clicks, 'X', p.x, 'Y', p.y, 'Modifiers', p.modifiers);
            RunQueue();
            RunCallback(jComp, 'MousePressedCallback', ev);
            RunCallback(jComp, 'MouseReleasedCallback', ev);
            RunCallback(jComp, 'MouseClickedCallback', ev);
        case 'key'
            ev = struct('KeyCode', p.keyCode, 'KeyChar', p.character, 'Modifiers', p.modifiers);
            RunCallback(jComp, 'KeyPressedCallback', ev);
            RunCallback(jComp, 'KeyTypedCallback', ev);
            RunCallback(jComp, 'KeyReleasedCallback', ev);
        case 'link'
            fcn = java_getcb(jComp, 'HyperlinkUpdateCallback');
            if ~isempty(fcn)
                bst_call(fcn, jComp, javax.swing.event.HyperlinkEvent(jComp, p.url));
            end
        case 'drop'
            if isa(jComp, 'org.brainstorm.tree.BstTree')
                handler = org.brainstorm.dnd.TreeDropTransferHandler();
                bst_call(@importData, handler, jComp, bst_web_tree('GetNodes', cellstr(p.ids)));
            end
        case 'close'
            fcn = java_getcb(jComp, 'WindowClosingCallback');
            if isempty(fcn)
                jComp.dispose();
            else
                RunCallback(jComp, 'WindowClosingCallback', []);
            end
    end
    RunQueue();
end

function SetValue(jComp, value, isMoving)
    switch builtin('class', jComp)
        case {'javax.swing.JTextField', 'javax.swing.JTextArea', 'javax.swing.JEditorPane'}
            % The browser has this value already
            jComp.Text = char(value);
        case 'javax.swing.JSpinner'
            value = max(jComp.Model.Minimum, min(jComp.Model.Maximum, double(value)));
            % Callback of the text: same as typing the value and pressing Enter
            if ~isempty(jComp.Editor) && ~isempty(java_getcb(jComp.Editor, 'KeyReleasedCallback'))
                jComp.Editor.Text = num2str(value);
                RunCallback(jComp.Editor, 'KeyReleasedCallback', struct('KeyCode', 10, 'KeyChar', char(10)));
                return;
            end
            jComp.Model.setValue(value);
            if isfield(jComp.Model.Callbacks, 'StateChangedCallback')
                Fire(jComp.Model, 'StateChangedCallback');
            end
        case 'javax.swing.JSlider'
            jComp.IsMoving = isMoving;
            jComp.setValue(value);
            % Last value: the callback must know that the mouse was released
            jComp.fire('StateChangedCallback', struct('IsMoving', isMoving));
        case 'javax.swing.JComboBox'
            if ischar(value)
                jComp.setSelectedItem(value);
            else
                jComp.setSelectedIndex(value);
            end
        case {'javax.swing.JList', 'org.brainstorm.list.BstClusterList'}
            jComp.IsMoving = false;
            jComp.setSelectedIndices(value);
        case 'javax.swing.JTabbedPane'
            jComp.setSelectedIndex(value);
        case 'org.brainstorm.tree.BstTree'
            nodes = jComp.getNodes();
            jComp.SelNodes = nodes(value + 1);
        case 'javax.swing.JTable'
            if isstruct(value)
                rows = value.row;
                % Channel editor: modifies all the selected channels, except for their index
                isIndex = isa(jComp.Columns{value.column + 1}.Editor, 'org.brainstorm.table.IntegerCellEditor');
                if isa(jComp.Model, 'org.brainstorm.table.ChannelTableModel') && ismember(rows, jComp.iSelected) && ~isIndex
                    rows = jComp.iSelected;
                end
                for row = rows(:)'
                    value.row = row;
                    jComp.Model.setValueAt(ConvertCell(jComp, value), row, value.column);
                end
            else
                jComp.setSelectedRows(value);
            end
    end
end

% Same type as the previous value
function value = ConvertCell(jTable, p)
    value = p.value;
    old   = jTable.Model.getValueAt(p.row, p.column);
    if islogical(old)
        value = logical(value);
    elseif isnumeric(old) && ~isempty(old) && ischar(value)
        num   = sscanf(regexprep(value, '[\[\],;]', ' '), '%f');
        value = old;
        % Position of a sensor: always 3 values
        if (numel(num) == numel(old))
            value(:) = num;
        end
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
