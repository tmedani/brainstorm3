function varargout = panel_assistant(varargin)
% PANEL_ASSISTANT: AI assistant (Claude Code or Codex) running in a terminal embedded in the Brainstorm window.
%
% USAGE:  bstPanel = panel_assistant('CreatePanel')
%                    panel_assistant('Start')         % Start the assistant in the embedded terminal (or in a system terminal if not available)
%                    panel_assistant('Stop')          % Stop the assistant
%                    panel_assistant('StartSystem')   % Start the assistant in a system terminal
%                    panel_assistant('Connect', mode, isInteractive=1)  % Let the assistant execute code in this session: '' (no), 'brainstorm', 'matlab'
%                    panel_assistant('Close')         % Stop the assistant and disconnect it from Brainstorm
%                    panel_assistant('PopOut')        % Move the terminal to a separate window
%                    panel_assistant('PopIn')         % Move the terminal back to the Brainstorm window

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
    % Create tools panel
    jPanelNew = gui_component('Panel');

    % ===== TOOLBAR =====
    jMenuBar = gui_component('MenuBar', jPanelNew, BorderLayout.NORTH);
        jToolbar = gui_component('Toolbar', jMenuBar);
        jToolbar.setPreferredSize(TB_DIM);
        jToolbar.setOpaque(0);
        jButtonStart  = gui_component('ToolbarButton', jToolbar, [], '', {IconLoader.ICON_RUN, TB_DIM}, 'Start the assistant', @(h,ev)bst_call(@Start));
        jButtonStop   = gui_component('ToolbarButton', jToolbar, [], '', {IconLoader.ICON_DELETE, TB_DIM}, 'Stop the assistant', @(h,ev)bst_call(@Stop));
        jToolbar.addSeparator();
        jButtonConnect = gui_component('ToolbarButton', jToolbar, [], '', {IconLoader.ICON_CONNECTN, TB_DIM}, '<HTML><B>Connect to Brainstorm</B>:<BR>Select if and how the assistant can execute code in this session', @(h,ev)bst_call(@ShowConnectMenu));
        jToolbar.addSeparator();
        jButtonPop    = gui_component('ToolbarButton', jToolbar, [], '', {IconLoader.ICON_RESIZE, TB_DIM}, 'Open in a separate window', @(h,ev)bst_call(@TogglePopOut));
        jButtonSystem = gui_component('ToolbarButton', jToolbar, [], '', {IconLoader.ICON_TERMINAL, TB_DIM}, 'Start in a system terminal', @(h,ev)bst_call(@StartSystem));
        jButtonFolder = gui_component('ToolbarButton', jToolbar, [], '', {IconLoader.ICON_FOLDER_OPEN, TB_DIM}, 'Open the workspace folder', @(h,ev)bst_call(@OpenWorkspace));

    % ===== TERMINAL =====
    jPanelTerm = gui_component('Panel');
    jPanelNew.add(jPanelTerm, BorderLayout.CENTER);
    % ===== STATUS =====
    jLabelStatus = gui_component('label', jPanelNew, BorderLayout.SOUTH, ' ');
    % Button not displayed: clicked by the terminal when the process stops
    jButtonExit = gui_component('Button', [], [], '', [], [], @(h,ev)bst_call(@UpdatePanel));

    % Create the BstPanel object that is returned by the function
    % => constructor BstPanel(jHandle, panelName, sControls)
    bstPanelNew = BstPanel(panelName, ...
                           jPanelNew, ...
                           struct('jButtonStart',  jButtonStart, ...
                                  'jButtonStop',   jButtonStop, ...
                                  'jButtonConnect', jButtonConnect, ...
                                  'jButtonPop',    jButtonPop, ...
                                  'jButtonSystem', jButtonSystem, ...
                                  'jButtonFolder', jButtonFolder, ...
                                  'jButtonExit',   jButtonExit, ...
                                  'jPanelTerm',    jPanelTerm, ...
                                  'jLabelStatus',  jLabelStatus));
    % Initial state
    jButtonStop.setEnabled(0);
    jButtonPop.setEnabled(0);
    ShowMessage(jPanelTerm, ['Runs <B>Claude Code</B> or <B>Codex</B>, if installed on this computer, in a dedicated folder.<BR><BR>' ...
                             'Click on <B>RUN</B> to start.<BR><BR>' ...
                             'By default, the assistant only writes scripts for you. To let it execute code in Brainstorm, ' ...
                             'click on <B>Connect to Brainstorm</B> in the toolbar.<BR><BR>' ...
                             '<I>Your messages and the files read by the assistant are sent to the provider of this tool: ' ...
                             'check that this is allowed for your data.</I>']);
end


%% =================================================================================
%  === EXTERNAL CALLBACKS  =========================================================
%  =================================================================================
%% ===== START =====
function Start()
    ctrl = bst_get('PanelControls', 'Assistant');
    if isempty(ctrl) || IsRunning()
        return;
    end
    % Find program
    Cli = GetCli();
    if isempty(Cli)
        return;
    end
    % Close previous terminal
    Stop();
    % Load the embedded terminal
    jEngine = [];
    [isOk, msg] = bst_assistant('IsTerminalSupported');
    if isOk
        [isOk, msg] = bst_assistant('InstallTerminal', 1);
    end
    if isOk
        [jEngine, msg] = bst_assistant('CreateEngine');
    end
    % If it is not available: use the system terminal
    if isempty(jEngine)
        disp(['BST> Assistant: ' strrep(msg, char(10), [10 'BST> '])]);
        StartSystem();
        return;
    end
    WorkDir = bst_assistant('GetWorkspace');
    try
        % Display terminal
        jTerm = CallEngine(jEngine, 'create', {round(12 * bst_get('InterfaceScaling') / 100)});
        setappdata(0, 'BstAssistant', struct('jEngine', jEngine, 'jTerm', jTerm, 'jFrame', [], 'CliName', Cli.Name));
        ShowComponent(ctrl.jPanelTerm, jTerm);
        % The process must start after the terminal is displayed, to get the correct size
        drawnow;
        CallEngine(jEngine, 'launch', {strjoin(Cli.Command, char(10)), WorkDir, bst_fileparts(Cli.Path), strjoin(strcat(Cli.Env(:,1)', '=', Cli.Env(:,2)'), char(10)), ctrl.jButtonExit});
    catch
        errMsg = lasterr;
        Stop();
        bst_error(errMsg, 'Assistant', 0);
        return;
    end
    UpdatePanel();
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
    catch
        disp(['BST> Assistant: ' lasterr]);
    end
    % Update panel
    ctrl = bst_get('PanelControls', 'Assistant');
    if ~isempty(ctrl)
        ShowMessage(ctrl.jPanelTerm, 'The assistant is stopped.');
        UpdatePanel();
    end
end


%% ===== START IN SYSTEM TERMINAL =====
function StartSystem()
    Cli = GetCli();
    if isempty(Cli)
        return;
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
    gui_component('MenuItem', jPopup, [], 'Help: Which option to choose?', IconLoader.ICON_EDIT, [], @(h,ev)bst_call(@ShowConnectHelp));
    gui_brainstorm('ShowPopup', jPopup, ctrl.jButtonConnect, 0);
end

function ShowConnectHelp()
    view_text(bst_fullfile(bst_get('BrainstormDocDir'), 'assistant', 'connect_help.txt'), 'Connect the assistant to Brainstorm', 1);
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
        strMsg = [strMsg 'The assistant will be restarted: the current conversation will be closed.' 10 10];
    end
    if isInteractive && ~isempty(strMsg) && ~java_dialog('confirm', [strMsg 'Continue?' 10 10], 'Connect to Brainstorm')
        return;
    end
    % Apply changes
    errMsg = '';
    if isRestart
        Stop();
    end
    if isempty(mode)
        bst_assistant('Disconnect');
    else
        [sConnect, errMsg] = bst_assistant('Connect', mode);
    end
    UpdatePanel();
    if ~isempty(errMsg)
        bst_error([errMsg 10 10 'See the menu "Help" of the button "Connect to Brainstorm".'], 'Assistant', 0);
    elseif isRestart
        Start();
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


%% ===== UPDATE PANEL =====
% Also called when the process stops: the terminal stays displayed, so that the last messages can be read
function UpdatePanel()
    ctrl = bst_get('PanelControls', 'Assistant');
    if isempty(ctrl)
        return;
    end
    sAssist = getappdata(0, 'BstAssistant');
    isRunning = IsRunning();
    ctrl.jButtonStart.setEnabled(~isRunning);
    ctrl.jButtonStop.setEnabled(isRunning);
    ctrl.jButtonPop.setEnabled(~isempty(sAssist));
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
    ShowMessage(ctrl.jPanelTerm, 'The assistant is displayed in a separate window.<BR><BR>Close this window to move it back here.');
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
        bst_error(['No assistant was found on this computer.' 10 10 ...
            'Install one of the following programs, and log in from a system terminal:' 10 ...
            ' - Claude Code: https://code.claude.com/docs' 10 ...
            ' - Codex: https://developers.openai.com/codex/cli' 10 10 ...
            'If it is already installed: add it to the system path and restart Matlab.'], 'Assistant', 0);
        return;
    end
    % Connect to Brainstorm, if allowed by the user
    sConnect = bst_assistant('GetConnection');
    if ~isempty(sConnect)
        Cli = bst_assistant('ConnectCli', Cli, sConnect);
    end
end

%% ===== CALL ENGINE =====
% Call a function of java/bst_terminal.js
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
