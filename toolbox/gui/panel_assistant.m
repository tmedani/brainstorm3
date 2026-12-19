function varargout = panel_assistant(varargin)
% PANEL_ASSISTANT: AI assistant (Claude Code or Codex) running in the Brainstorm window, in a chat or in a terminal.
%
% USAGE:  bstPanel = panel_assistant('CreatePanel')
%                    panel_assistant('Start', view=[], isContinue=0)  % Start the assistant in the view 'chat' or 'terminal' (default: selected view)
%                    panel_assistant('SetView', view) % Continue the conversation in the other view
%                    panel_assistant('NewChat')       % Start a new conversation
%                    panel_assistant('Stop')          % Stop the assistant
%                    panel_assistant('StartSystem')   % Start the assistant in a system terminal
%                    panel_assistant('SelectCli', CliName)  % Select the program: 'claude', 'codex', 'codex_local', 'gemini', 'copilot'. Restarts the assistant with a new conversation
%                    panel_assistant('Connect', mode, isInteractive=1)  % Let the assistant execute code in this session: '' (no), 'brainstorm', 'matlab'
%                    panel_assistant('Close')         % Stop the assistant and disconnect it from Brainstorm
%                    panel_assistant('PopOut')        % Move the assistant to a separate window
%                    panel_assistant('PopIn')         % Move the assistant back to the Brainstorm window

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


%% ===== CREATE PANEL =====
function bstPanelNew = CreatePanel() %#ok<DEFNU>
    panelName = 'Assistant';
    % Java initializations
    import java.awt.*;
    import javax.swing.*;
    import org.brainstorm.icon.*;
    TB_DIM = java_scaled('dimension', 25, 25);
    BUTTON_DIM = java_scaled('dimension', 22, 25);   % Narrow buttons: all the toolbar must fit in the default width of the tab
    % Create tools panel
    jPanelNew = gui_component('Panel');

    % ===== TOOLBAR =====
    jMenuBar = gui_component('MenuBar', jPanelNew, BorderLayout.NORTH);
        jToolbar = gui_component('Toolbar', jMenuBar);
        jToolbar.setPreferredSize(TB_DIM);
        jToolbar.setOpaque(0);
        jGroupView = java_create('javax.swing.ButtonGroup');
        jToggleChat = gui_component('ToolbarToggle', jToolbar, [], 'Chat', {jGroupView}, '<HTML><B>Chat</B>: messages, and buttons to approve or reject the actions.<BR>Nothing to download.', @(h,ev)bst_call(@SetView, 'chat'));
        jToggleTerm = gui_component('ToolbarToggle', jToolbar, [], 'Terminal', {jGroupView}, '<HTML><B>Terminal</B>: original interface of the program, with all its commands.', @(h,ev)bst_call(@SetView, 'terminal'));
        jToggleChat.setSelected(1);
        jToolbar.addSeparator();
        jButtonStart  = gui_component('ToolbarButton', jToolbar, [], '', {IconLoader.ICON_RUN, BUTTON_DIM}, 'Start the assistant', @(h,ev)bst_call(@Start));
        jButtonStop   = gui_component('ToolbarButton', jToolbar, [], '', {IconLoader.ICON_DELETE, BUTTON_DIM}, 'Stop the assistant', @(h,ev)bst_call(@Stop));
        jButtonNew    = gui_component('ToolbarButton', jToolbar, [], '', {IconLoader.ICON_PLUS, BUTTON_DIM}, 'New conversation', @(h,ev)bst_call(@NewChat));
        jToolbar.addSeparator();
        jButtonConnect = gui_component('ToolbarButton', jToolbar, [], '', {IconLoader.ICON_CONNECTN, BUTTON_DIM}, '<HTML><B>Connect to Brainstorm</B>:<BR>Select if and how the assistant can execute code in this session', @(h,ev)bst_call(@ShowConnectMenu));
        jButtonPopOut = gui_component('ToolbarButton', jToolbar, [], '', {IconLoader.ICON_LAYOUT_CASCADE, BUTTON_DIM}, 'Open in a separate window', @(h,ev)bst_call(@TogglePopOut));
        jButtonMenu   = gui_component('ToolbarButton', jToolbar, [], '', {IconLoader.ICON_MENU, BUTTON_DIM}, 'More options', @(h,ev)bst_call(@ShowOptionsMenu));

    % ===== CHAT OR TERMINAL =====
    jPanelTerm = gui_component('Panel');
    jPanelNew.add(jPanelTerm, BorderLayout.CENTER);
    % ===== STATUS =====
    jLabelStatus = gui_component('label', jPanelNew, BorderLayout.SOUTH, ' ');
    % Buttons not displayed: clicked by the chat or the terminal when the process stops, and by the chat to request an action
    jButtonExit   = gui_component('Button', [], [], '', [], [], @(h,ev)bst_call(@UpdatePanel));
    jButtonAction = gui_component('Button', [], [], '', [], [], @(h,ev)bst_call(@ChatAction, char(ev.getActionCommand())));

    % Create the BstPanel object that is returned by the function
    % => constructor BstPanel(jHandle, panelName, sControls)
    bstPanelNew = BstPanel(panelName, ...
                           jPanelNew, ...
                           struct('jToggleChat',   jToggleChat, ...
                                  'jToggleTerm',   jToggleTerm, ...
                                  'jButtonStart',  jButtonStart, ...
                                  'jButtonStop',   jButtonStop, ...
                                  'jButtonNew',    jButtonNew, ...
                                  'jButtonConnect', jButtonConnect, ...
                                  'jButtonPopOut', jButtonPopOut, ...
                                  'jButtonMenu',   jButtonMenu, ...
                                  'jButtonExit',   jButtonExit, ...
                                  'jButtonAction', jButtonAction, ...
                                  'jPanelTerm',    jPanelTerm, ...
                                  'jLabelStatus',  jLabelStatus));
    % Initial state
    jButtonStop.setEnabled(0);
    jButtonNew.setEnabled(0);
    jButtonPopOut.setEnabled(0);
    ShowStartPage(jPanelTerm);
end


%% =================================================================================
%  === EXTERNAL CALLBACKS  =========================================================
%  =================================================================================
%% ===== START =====
% INPUTS:
%    - view       : 'chat', 'terminal', or [] for the view selected in the toolbar
%    - isContinue : If 1, restart the program and continue the current conversation
function Start(view, isContinue)
    if (nargin < 2) || isempty(isContinue)
        isContinue = 0;
    end
    ctrl = bst_get('PanelControls', 'Assistant');
    if isempty(ctrl) || (~isContinue && IsRunning())
        return;
    end
    if (nargin < 1) || isempty(view)
        if ctrl.jToggleTerm.isSelected()
            view = 'terminal';
        else
            view = 'chat';
        end
    end
    isChat = strcmp(view, 'chat');
    sOld = getappdata(0, 'BstAssistant');
    isContinue = isContinue && ~isempty(sOld);
    % When restarting the program in the chat: keep the messages displayed
    isKeepChat = isContinue && isChat && strcmp(sOld.View, 'chat');
    % Find program
    Cli = GetCli();
    if isempty(Cli)
        UpdatePanel();
        return;
    end
    % Load the chat or the embedded terminal
    if isKeepChat
        jEngine = sOld.jEngine;
    else
        [jEngine, msg] = LoadEngine(view);
        if isempty(jEngine)
            disp(['BST> Assistant: ' strrep(msg, char(10), [10 'BST> '])]);
            % If it is not available: use the system terminal, or stay in the current view
            if ~isContinue
                StartSystem();
            end
            UpdatePanel();
            return;
        end
    end
    % Stop the program, then find the conversation to continue
    sSession = [];
    if isContinue
        SessionId = sOld.SessionId;
        minTime = sOld.StartTime;
        if strcmp(sOld.View, 'chat')
            sState = jsondecode(char(CallEngine(sOld.jEngine, 'getState', {})));
            SessionId = sState.sessionId;
            minTime = [];
        end
        if isKeepChat
            CallEngine(jEngine, 'stop', {});
        else
            Stop();
        end
        if strcmp(sOld.CliName, Cli.Name)
            sSession = bst_assistant('FindSession', Cli.Name, SessionId, minTime);
            % Agent Client Protocol: the program does not save its conversations in known files, the chat asks to continue it (session/load)
            if isempty(sSession) && isKeepChat && strcmp(Cli.Protocol, 'acp') && ~isempty(SessionId)
                sSession = struct('Id', SessionId, 'File', '');
            end
        end
    else
        Stop();
    end
    isResume = ~isempty(sSession);
    if isResume
        SessionId = sSession.Id;
    elseif strcmp(Cli.Name, 'claude')
        SessionId = char(java.util.UUID.randomUUID());
    else
        SessionId = '';
    end
    % Set command line, and connect to Brainstorm if it was allowed by the user
    Cli = bst_assistant('SetView', Cli, view, SessionId, isResume);
    sConnect = bst_assistant('GetConnection');
    if ~isempty(sConnect)
        Cli = bst_assistant('ConnectCli', Cli, sConnect);
    end
    WorkDir = bst_assistant('GetWorkspace');
    try
        % Display chat or terminal
        if isKeepChat
            sAssist = sOld;
        else
            jTerm = CallEngine(jEngine, 'create', {round(12 * bst_get('InterfaceScaling') / 100)});
            sAssist = struct('jEngine', jEngine, 'jTerm', jTerm, 'jFrame', [], 'View', view);
            ShowComponent(ctrl.jPanelTerm, jTerm);
        end
        sAssist.CliName   = Cli.Name;
        sAssist.SessionId = SessionId;
        sAssist.StartTime = now;
        setappdata(0, 'BstAssistant', sAssist);
        % The process must start after the terminal is displayed, to get the correct size
        drawnow;
        launchArgs = {strjoin(Cli.Command, char(10)), WorkDir, bst_fileparts(Cli.Path), strjoin(strcat(Cli.Env(:,1)', '=', Cli.Env(:,2)'), char(10)), ctrl.jButtonExit};
        if isChat
            bstVersion = bst_get('Version');
            sConf = struct('cli', Cli.Name, 'protocol', Cli.Protocol, 'label', GetCliLabel(Cli.Name), 'version', bstVersion.Version, 'sessionId', SessionId, ...
                'isResume', isResume, 'isHistory', isResume && ~isKeepChat, 'historyFile', '', 'mcpServer', '', 'localProvider', Cli.Local, 'localModel', '');
            % Agent Client Protocol: the connection to Brainstorm is sent in the messages
            sConf.acpServers = bst_assistant('GetAcpServers', sConnect);
            sConf.isCompiled = bst_iscompiled();
            % Local model: default model of Codex for this provider
            if ~isempty(Cli.Local)
                sConf.localModel = bst_assistant('GetLocalDefaultModel', Cli.Local);
            end
            if isResume
                sConf.historyFile = sSession.File;
            end
            if ~isempty(sConnect)
                sConf.mcpServer = sConnect.Mode;
            end
            % Menu of models: selected model, and list {name, label}
            sModel = bst_get('AssistantModel');
            sConf.model  = sModel.(Cli.Name);
            Models = bst_assistant('GetModels', Cli.Name, Cli.Local);
            sConf.models = struct('name', Models(:,1), 'label', Models(:,2));
            % Menus of efforts and modes: selected value, and list (empty: no menu)
            sConf.effort  = bst_assistant('GetEffort', Cli.Name);
            Efforts = bst_assistant('GetEfforts', Cli.Name);
            sConf.efforts = struct('name', Efforts(:,1), 'label', Efforts(:,2));
            sConf.mode    = bst_assistant('GetMode', Cli.Name);
            Modes = bst_assistant('GetModes', Cli.Name);
            sConf.modes   = struct('name', Modes(:,1), 'label', Modes(:,2), 'short', Modes(:,3), 'tip', Modes(:,4));
            % Other programs installed: proposed in the same menu
            sConf.clis = {};
            sAll = bst_assistant('FindAllCli');
            for i = 1:length(sAll)
                if ~strcmp(sAll(i).Name, Cli.Name)
                    sConf.clis{end+1} = struct('name', sAll(i).Name, 'label', GetCliLabel(sAll(i).Name));
                end
            end
            launchArgs = [launchArgs, {ctrl.jButtonAction, jsonencode(sConf)}];
        end
        CallEngine(jEngine, 'launch', launchArgs);
    catch
        errMsg = lasterr;
        Stop();
        bst_error(errMsg, 'Assistant', 0);
        return;
    end
    UpdatePanel();
    % Keep the separate window
    if isContinue && ~isKeepChat && ~isempty(sOld.jFrame)
        PopOut();
    end
end

function [jEngine, msg] = LoadEngine(view)
    jEngine = [];
    [isOk, msg] = bst_assistant('IsTerminalSupported');
    if isOk && strcmp(view, 'terminal')
        [isOk, msg] = bst_assistant('InstallTerminal', 1);
    end
    if isOk
        [jEngine, msg] = bst_assistant('CreateEngine', view);
    end
end


%% ===== SET VIEW =====
% The chat and the terminal are two different interfaces of the program: it has to be restarted, and continues the same conversation
function SetView(view)
    sAssist = getappdata(0, 'BstAssistant');
    if isempty(sAssist)
        ctrl = bst_get('PanelControls', 'Assistant');
        ctrl.jToggleChat.setSelected(strcmp(view, 'chat'));
        ctrl.jToggleTerm.setSelected(strcmp(view, 'terminal'));
        return;
    elseif strcmp(sAssist.View, view)
        return;
    end
    if IsBusy() && ~java_dialog('confirm', ['The assistant is working: switching to the other view will interrupt it.' 10 10 'Continue?' 10 10], 'Assistant')
        UpdatePanel();
        return;
    end
    Start(view, 1);
end


%% ===== NEW CONVERSATION =====
function NewChat() %#ok<DEFNU>
    sAssist = getappdata(0, 'BstAssistant');
    if ~isempty(sAssist)
        if IsBusy() && ~java_dialog('confirm', ['The assistant is working: starting a new conversation will interrupt it.' 10 10 'Continue?' 10 10], 'Assistant')
            return;
        end
        Stop();
        Start(sAssist.View);
    else
        Start();
    end
end


%% ===== CHAT ACTION =====
% Buttons of the chat that need Matlab
function ChatAction(action) %#ok<DEFNU>
    switch (action)
        case 'connect'
            Connect('brainstorm');
        case 'restart'
            Start('chat', 1);
        case 'signin'
            Cli = GetCli();
            if ~isempty(Cli)
                errMsg = bst_assistant('SignIn', Cli, bst_assistant('GetWorkspace'));
                if ~isempty(errMsg)
                    bst_error(errMsg, 'Assistant', 0);
                end
            end
        otherwise
            % Program selected in the menu of the chat: 'cli:<name>'
            if strncmp(action, 'cli:', 4)
                SelectCli(action(5:end));
                return;
            end
            % Model, effort or mode selected in the menus of the chat: 'model:<cli>:<name>', 'effort:<cli>:<name>', 'mode:<cli>:<name>', saved for the next sessions
            iSep = find(action == ':', 1);
            if ~isempty(iSep) && ismember(action(1:iSep-1), {'model', 'effort', 'mode'})
                prefName = ['Assistant', upper(action(1)), action(2:iSep-1)];
                parts = str_split(action, ':', 0);
                sPref = bst_get(prefName);
                if (length(parts) >= 2) && isfield(sPref, parts{2})
                    sPref.(parts{2}) = strjoin(parts(3:end), ':');
                    bst_set(prefName, sPref);
                end
            end
    end
end


%% ===== STOP =====
function Stop()
    sAssist = getappdata(0, 'BstAssistant');
    if isempty(sAssist)
        return;
    end
    rmappdata(0, 'BstAssistant');
    % Close separate window
    if ~isempty(sAssist.jFrame)
        sAssist.jFrame.dispose();
    end
    % Stop process
    try
        CallEngine(sAssist.jEngine, 'stop', {});
        if strcmp(sAssist.View, 'chat')
            CallEngine(sAssist.jEngine, 'dispose', {});
        end
    catch
        disp(['BST> Assistant: ' lasterr]);
    end
    % Update panel
    ctrl = bst_get('PanelControls', 'Assistant');
    if ~isempty(ctrl)
        ShowStartPage(ctrl.jPanelTerm);
        UpdatePanel();
    end
end


%% ===== START IN SYSTEM TERMINAL =====
function StartSystem()
    Cli = GetCli();
    if isempty(Cli)
        return;
    end
    % Model selected by the user
    Cli = bst_assistant('SetModel', Cli);
    % Connect to Brainstorm, if allowed by the user
    sConnect = bst_assistant('GetConnection');
    if ~isempty(sConnect)
        Cli = bst_assistant('ConnectCli', Cli, sConnect);
    end
    errMsg = bst_assistant('OpenSystemTerminal', Cli, bst_assistant('GetWorkspace'));
    if ~isempty(errMsg)
        bst_error(errMsg, 'Assistant', 0);
        return;
    end
    ctrl = bst_get('PanelControls', 'Assistant');
    if ~isempty(ctrl) && ~IsRunning()
        ctrl.jLabelStatus.setText(['  ' Cli.Name ': in system terminal']);
    end
end


%% ===== OPTIONS MENU =====
function ShowOptionsMenu() %#ok<DEFNU>
    import org.brainstorm.icon.*;
    ctrl = bst_get('PanelControls', 'Assistant');
    jPopup = java_create('javax.swing.JPopupMenu');
    gui_component('MenuItem', jPopup, [], 'Start in a system terminal', IconLoader.ICON_TERMINAL, [], @(h,ev)bst_call(@StartSystem));
    gui_component('MenuItem', jPopup, [], 'Open the workspace folder', IconLoader.ICON_FOLDER_OPEN, [], @(h,ev)bst_call(@OpenWorkspace));
    bst_skills('AddMenu', jPopup);
    % Program: all the programs supported. Not installed: opens the installation instructions
    jPopup.addSeparator();
    sAll = bst_assistant('FindAllCli');
    Cli = bst_assistant('FindCli');
    sProgs = bst_assistant('GetPrograms');
    for i = 1:length(sProgs)
        isInstalled = ~isempty(sAll) && any(strcmp({sAll.Name}, sProgs(i).Id));
        if isInstalled
            jItem = gui_component('RadioMenuItem', jPopup, [], ['Program: ' sProgs(i).Label], [], ...
                ['<HTML>Run <B>' sProgs(i).Label '</B> in the chat and in the terminal.<BR>' sProgs(i).Access '<BR>Starts a new conversation.'], ...
                @(h,ev)bst_call(@SelectCli, sProgs(i).Id));
            jItem.setSelected(~isempty(Cli) && strcmp(Cli.Name, sProgs(i).Id));
        else
            gui_component('MenuItem', jPopup, [], ['Install: ' sProgs(i).Label '...'], [], ...
                ['<HTML><B>Not installed on this computer</B>: click to open the installation instructions.<BR>' sProgs(i).Access '<BR>Restart Matlab after the installation.'], ...
                @(h,ev)web(sProgs(i).Url, '-browser'));
        end
    end
    jPopup.addSeparator();
    gui_component('MenuItem', jPopup, [], 'Help: User guide', IconLoader.ICON_EDIT, [], @(h,ev)bst_call(@ShowHelp));
    gui_brainstorm('ShowPopup', jPopup, ctrl.jButtonMenu, 0);
end

function ShowHelp()
    view_text(bst_fullfile(bst_get('BrainstormDocDir'), 'assistant', 'assistant_help.txt'), 'Brainstorm assistant: User guide', 1);
end


%% ===== SELECT PROGRAM =====
% Select the program used in the chat and the terminal: 'claude', 'codex', 'codex_local', 'gemini', 'copilot'. Saved for the next sessions
% The conversations cannot be continued with another program: if the assistant is running, it restarts with a new conversation
function SelectCli(CliName)
    Cli = bst_assistant('FindCli');
    sAssist = getappdata(0, 'BstAssistant');
    % Program currently displayed, if any
    if ~isempty(sAssist) && ~isempty(Cli)
        Cli.Name = sAssist.CliName;
    end
    if isempty(Cli) || strcmp(Cli.Name, CliName)
        return;
    end
    if ~isempty(sAssist)
        strMsg = ['Switch to ' GetCliLabel(CliName) '?' 10 10 GetCliLabel(CliName) ' will start a new conversation: it does not know the messages of ' GetCliLabel(Cli.Name) '.' 10 10];
        if IsBusy()
            strMsg = [strMsg 'The assistant is working: it will be interrupted.' 10 10];
        end
        if ~java_dialog('confirm', [strMsg 'Continue?' 10 10], 'Assistant')
            return;
        end
    end
    bst_set('AssistantCli', CliName);
    if ~isempty(sAssist)
        Start(sAssist.View, 1);
    else
        UpdatePanel();
    end
end


%% ===== CONNECT TO BRAINSTORM =====
function ShowConnectMenu()
    import org.brainstorm.icon.*;
    ctrl = bst_get('PanelControls', 'Assistant');
    jPopup = java_create('javax.swing.JPopupMenu');
    % Current mode
    sConnect = bst_assistant('GetConnection');
    if isempty(sConnect)
        curMode = '';
    else
        curMode = sConnect.Mode;
    end
    % No connection
    jItem = gui_component('RadioMenuItem', jPopup, [], 'Not connected: scripts only', [], ...
        '<HTML><B>Default</B>: the assistant cannot execute anything in Brainstorm.<BR>It writes scripts, that you run with the menu File &gt; Execute script.', ...
        @(h,ev)bst_call(@Connect, ''));
    jItem.setSelected(isempty(curMode));
    % Connection options
    sModes = bst_assistant('GetConnectModes');
    for i = 1:length(sModes)
        strTip = sModes(i).Tooltip;
        if ~isempty(sModes(i).Error)
            strTip = [strTip '<BR><BR><B>Not available</B>: ' sModes(i).Error]; %#ok<AGROW>
        end
        jItem = gui_component('RadioMenuItem', jPopup, [], sModes(i).Label, [], strTip, @(h,ev)bst_call(@Connect, sModes(i).Mode));
        jItem.setSelected(strcmp(curMode, sModes(i).Mode));
        jItem.setEnabled(isempty(sModes(i).Error));
    end
    % Help
    jPopup.addSeparator();
    gui_component('MenuItem', jPopup, [], 'Help: Which option to choose?', IconLoader.ICON_EDIT, [], @(h,ev)bst_call(@ShowHelp));
    gui_brainstorm('ShowPopup', jPopup, ctrl.jButtonConnect, 0);
end

% Change the connection mode: '' (not connected), 'brainstorm', 'matlab'
% Never connected automatically: the user has to accept for each session
function Connect(mode, isInteractive)
    if (nargin < 2) || isempty(isInteractive)
        isInteractive = 1;
    end
    % Nothing to change
    sConnect = bst_assistant('GetConnection');
    if (isempty(sConnect) && isempty(mode)) || (~isempty(sConnect) && strcmp(sConnect.Mode, mode))
        return;
    end
    % The assistant reads the connection settings when it starts. Exception: the Brainstorm server can be stopped at any time
    isRestart = IsRunning() && ~(isempty(mode) && strcmp(sConnect.Mode, 'brainstorm'));
    % Select the program of the Matlab MCP Server
    if strcmp(mode, 'matlab') && isInteractive && isempty(bst_assistant('FindMatlabMcp'))
        java_dialog('msgbox', ['The program "matlab-mcp-server" was not found on this computer.' 10 10 ...
            'If it is already installed: select it in the next window.' 10 ...
            'Otherwise: click on Cancel, and see the installation instructions in the menu "Help".' 10 10], 'Matlab MCP Server');
        ProgFile = java_getfile('open', 'Select program: matlab-mcp-server', '', 'single', 'files', {{'*'}, 'All files (*.*)', 'ALL'}, 0);
        if isempty(ProgFile)
            return;
        end
        bst_set('MatlabMcpExe', ProgFile);
    end
    % Ask for confirmation
    strMsg = '';
    if ~isempty(mode)
        strMsg = ['Allow the assistant to execute code in this session of Brainstorm and Matlab?' 10 10 ...
            'It will have access to everything you can access: your database and your files.' 10 ...
            'The assistant asks for your approval before executing code: read it before accepting.' 10 ...
            'The results it displays are sent to the provider of this tool.' 10 10];
    end
    if strcmp(mode, 'matlab') || (isempty(mode) && strcmp(sConnect.Mode, 'matlab'))
        strMsg = [strMsg 'Matlab MCP Server: this Matlab session remains shared on this computer until you close Matlab.' 10 10];
    end
    if isRestart
        strMsg = [strMsg 'The assistant will be restarted, and will continue the current conversation.' 10 10];
    end
    if isInteractive && ~isempty(strMsg) && ~java_dialog('confirm', [strMsg 'Continue?' 10 10], 'Connect to Brainstorm')
        return;
    end
    % Apply changes
    errMsg = '';
    if isempty(mode)
        bst_assistant('Disconnect');
    else
        [sConnect, errMsg] = bst_assistant('Connect', mode);
    end
    UpdatePanel();
    if ~isempty(errMsg)
        bst_error([errMsg 10 10 'See the menu "Help" of the button "Connect to Brainstorm".'], 'Assistant', 0);
    end
    if isRestart
        sAssist = getappdata(0, 'BstAssistant');
        Start(sAssist.View, 1);
    end
end


%% ===== CLOSE =====
function Close() %#ok<DEFNU>
    Stop();
    bst_assistant('Disconnect');
end


%% ===== IS RUNNING =====
function isRunning = IsRunning()
    sAssist = getappdata(0, 'BstAssistant');
    isRunning = ~isempty(sAssist) && strcmp(char(CallEngine(sAssist.jEngine, 'isRunning', {})), '1');
end


% The assistant is answering a message, or waiting for an approval. Not known for the terminal
function isBusy = IsBusy()
    isBusy = 0;
    sAssist = getappdata(0, 'BstAssistant');
    if ~isempty(sAssist) && strcmp(sAssist.View, 'chat') && IsRunning()
        sState = jsondecode(char(CallEngine(sAssist.jEngine, 'getState', {})));
        isBusy = sState.busy;
    end
end


%% ===== UPDATE PANEL =====
% Also called when the process stops: the last messages stay displayed
function UpdatePanel()
    ctrl = bst_get('PanelControls', 'Assistant');
    if isempty(ctrl)
        return;
    end
    sAssist = getappdata(0, 'BstAssistant');
    isRunning = IsRunning();
    ctrl.jButtonStart.setEnabled(~isRunning);
    ctrl.jButtonStop.setEnabled(isRunning);
    ctrl.jButtonNew.setEnabled(~isempty(sAssist));
    % Separate window
    ctrl.jButtonPopOut.setEnabled(~isempty(sAssist));
    if ~isempty(sAssist) && ~isempty(sAssist.jFrame)
        ctrl.jButtonPopOut.setToolTipText('Move back to the Brainstorm window');
    else
        ctrl.jButtonPopOut.setToolTipText('Open in a separate window');
    end
    if ~isempty(sAssist)
        ctrl.jToggleChat.setSelected(strcmp(sAssist.View, 'chat'));
        ctrl.jToggleTerm.setSelected(strcmp(sAssist.View, 'terminal'));
    end
    % Status
    if isempty(sAssist)
        strStatus = '  ';
    elseif isRunning
        strStatus = ['  ' sAssist.CliName ': running'];
    else
        strStatus = ['  ' sAssist.CliName ': stopped'];
    end
    sConnect = bst_assistant('GetConnection');
    if ~isempty(sConnect)
        strStatus = [strStatus '  [connected: ' sConnect.Label ']'];
    end
    ctrl.jLabelStatus.setText(strStatus);
    % The chat proposes to connect to Brainstorm
    if ~isempty(sAssist) && strcmp(sAssist.View, 'chat')
        CallEngine(sAssist.jEngine, 'setConnection', {num2str(~isempty(sConnect))});
    end
end


%% ===== POP OUT / POP IN =====
function TogglePopOut()
    sAssist = getappdata(0, 'BstAssistant');
    if ~isempty(sAssist) && isempty(sAssist.jFrame)
        PopOut();
    else
        PopIn();
    end
end

function PopOut()
    import org.brainstorm.icon.*;
    ctrl = bst_get('PanelControls', 'Assistant');
    sAssist = getappdata(0, 'BstAssistant');
    if isempty(ctrl) || isempty(sAssist) || ~isempty(sAssist.jFrame)
        return;
    end
    ShowMessage(ctrl.jPanelTerm, 'The assistant is displayed in a separate window.<BR><BR>To move it back here: click again on the button with two windows, or close the separate window.');
    % Create window
    jFrame = java_create('javax.swing.JFrame', 'Ljava.lang.String;', 'Brainstorm assistant');
    jFrame.setIconImage(IconLoader.ICON_APP.getImage());
    jFrame.setDefaultCloseOperation(javax.swing.JFrame.DO_NOTHING_ON_CLOSE);
    java_setcb(jFrame, 'WindowClosingCallback', @(h,ev)bst_call(@PopIn));
    ShowComponent(jFrame.getContentPane(), sAssist.jTerm);
    jFrame.setSize(java_scaled('dimension', 900, 600));
    jFrame.setLocationRelativeTo(bst_get('BstFrame'));
    java_call(jFrame, 'setVisible', 'Z', 1);
    % Save window
    sAssist.jFrame = jFrame;
    setappdata(0, 'BstAssistant', sAssist);
    UpdatePanel();
end

function PopIn()
    ctrl = bst_get('PanelControls', 'Assistant');
    sAssist = getappdata(0, 'BstAssistant');
    if isempty(ctrl) || isempty(sAssist) || isempty(sAssist.jFrame)
        return;
    end
    ShowComponent(ctrl.jPanelTerm, sAssist.jTerm);
    sAssist.jFrame.dispose();
    sAssist.jFrame = [];
    setappdata(0, 'BstAssistant', sAssist);
    UpdatePanel();
end


%% ===== OPEN WORKSPACE =====
function OpenWorkspace()
    bst_which(bst_fullfile(bst_assistant('GetWorkspace'), 'AGENTS.md'), 'explorer');
end


%% =================================================================================
%  === HELPERS =====================================================================
%  =================================================================================
%% ===== GET CLI =====
function Cli = GetCli()
    Cli = bst_assistant('FindCli');
    if isempty(Cli)
        sProgs = bst_assistant('GetPrograms');
        strList = '';
        for i = 1:length(sProgs)
            strList = [strList ' - ' sProgs(i).Label ': ' sProgs(i).Url 10 '      ' sProgs(i).Access 10]; %#ok<AGROW>
        end
        bst_error(['No assistant was found on this computer.' 10 10 ...
            'Install one of the following programs, and log in from a system terminal:' 10 strList 10 ...
            'Codex with a local model: install Codex and Ollama (or LM Studio).' 10 ...
            'If it is already installed: add it to the system path and restart Matlab.' 10 ...
            'See the menu "Help: User guide" for the free options.'], 'Assistant', 0);
    end
end

function label = GetCliLabel(CliName)
    sProgs = bst_assistant('GetPrograms');
    iProg = find(strcmp({sProgs.Id}, CliName), 1);
    if isempty(iProg)
        label = CliName;
    else
        label = sProgs(iProg).Label;
    end
end

%% ===== CALL ENGINE =====
% Call a function of java/bst_chat.js or java/bst_terminal.js
function res = CallEngine(jEngine, fcnName, args)
    jArgs = javaArray('java.lang.Object', length(args));
    for i = 1:length(args)
        if ischar(args{i})
            jArgs(i) = java.lang.String(args{i});
        elseif isnumeric(args{i})
            jArgs(i) = java.lang.Integer(args{i});
        else
            jArgs(i) = args{i};
        end
    end
    res = jEngine.invokeFunction(fcnName, jArgs);
    if ischar(res) && strncmp(res, 'ERROR: ', 7)
        error('BST:Assistant', '%s', res);
    end
end

%% ===== SHOW COMPONENT =====
function ShowComponent(jContainer, jComp)
    java_call(jContainer, 'removeAll');
    jContainer.add(jComp, java.awt.BorderLayout.CENTER);
    java_call(jContainer, 'revalidate');
    java_call(jContainer, 'repaint');
end

function ShowMessage(jContainer, msg)
    jLabel = gui_component('label', [], [], ['<HTML>' msg]);
    jLabel.setBorder(javax.swing.BorderFactory.createEmptyBorder(10,10,10,10));
    jLabel.setVerticalAlignment(javax.swing.SwingConstants.TOP);
    ShowComponent(jContainer, jLabel);
end

% Page displayed when the assistant is not running
function ShowStartPage(jContainer)
    jPanelStart = gui_component('Panel');
    jPanelStart.setBorder(javax.swing.BorderFactory.createEmptyBorder(10,10,10,10));
    jPanelButtons = java_create('javax.swing.JPanel', 'Ljava.awt.LayoutManager;', java.awt.GridLayout(2, 1, 0, 6));
    gui_component('Button', jPanelButtons, [], '<HTML><CENTER><B>Open the chat</B><BR>Ask questions, approve actions with a button</CENTER>', [], [], @(h,ev)bst_call(@Start, 'chat'));
    gui_component('Button', jPanelButtons, [], '<HTML><CENTER><B>Open the terminal</B><BR>Original interface, for advanced users</CENTER>', [], [], @(h,ev)bst_call(@Start, 'terminal'));
    jPanelStart.add(jPanelButtons, java.awt.BorderLayout.NORTH);
    jLabel = gui_component('label', [], [], ['<HTML><BR>Runs <B>Claude Code</B>, <B>Codex</B>, <B>Gemini CLI</B> or <B>GitHub Copilot CLI</B>, if installed on this computer, in a dedicated folder. ' ...
        'To change: arrow menu at the top right.<BR><BR>' ...
        '<B>No paid subscription?</B> Free options: Gemini CLI (Google account), Copilot CLI (free for students and teachers), ' ...
        'or a local model with Codex and Ollama (private, needs a recent GPU). Your university may also provide Claude or ChatGPT: ' ...
        'see the menu <I>Help: User guide</I>.<BR><BR>' ...
        'By default, the assistant only writes scripts for you. To let it execute code in Brainstorm, ' ...
        'click on <B>Connect to Brainstorm</B> in the toolbar.<BR><BR>' ...
        '<I>Your messages and the files read by the assistant are sent to the provider of this tool: ' ...
        'check that this is allowed for your data.</I>']);
    jLabel.setVerticalAlignment(javax.swing.SwingConstants.TOP);
    jPanelStart.add(jLabel, java.awt.BorderLayout.CENTER);
    ShowComponent(jContainer, jPanelStart);
end
