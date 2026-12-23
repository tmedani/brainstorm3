function varargout = bst_web( varargin )
% BST_WEB: Interface of Brainstorm in a web browser: connection between MATLAB and the gateway.
%
% USAGE:  bst_web('Start', BrainstormHomeDir, BrainstormDbDir, TemplateName) : Open the interface in the web browser
%         bst_web('Init',  BrainstormHomeDir, BrainstormDbDir, TemplateName) : Prepare this MATLAB, without the gateway (for the tests)
%         bst_web('Send', eventName, sEvent)                                 : Send an event to the browser
%         bst_web('Progress', commandName, ...)                              : Progress bar, see bst_progress.m
%         bst_web('Error', errTitle, errMsg, errDetails)                     : Error message, see bst_error.m
%         bst_web('ShowText', wndTitle, wndText)                            : Long text, see view_text.m
%         bst_web('NotAvailable', actionName)                                : Say that an action exists only on the desktop
%         [desc, bin] = bst_web('AddArray', bin, values)                    : Add a large array to an answer
%         answer  = bst_web('Ask', sQuestion)                                : Ask a question and wait for the answer
%         message = bst_web('CleanMessage', message)                         : Explain the errors caused by the missing Java
%
% NOTES:
%    - Typed in MATLAB, "brainstorm web" starts the gateway (web/gateway, Node.js) and returns.
%      The gateway starts another MATLAB, without Java and without any window. This second MATLAB calls
%      bst_web('Start') again, and stays in the loop that executes the commands of the browser.
%    - Format of the messages: web/README.md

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


%% ===== START =====
function Start(BrainstormHomeDir, BrainstormDbDir, TemplateName)
    % Not started by the gateway: start the gateway
    if isempty(getenv('BST_WEB_PORT'))
        StartGateway(BrainstormHomeDir, BrainstormDbDir);
        return;
    end
    % Connect to the gateway
    t = tcpclient('127.0.0.1', str2double(getenv('BST_WEB_PORT')), 'Timeout', 60);
    configureTerminator(t, 'LF');
    Connection(t);
    Write(struct('event', 'hello', 'secret', getenv('BST_WEB_SECRET'), 'release', version('-release')), {});
    % The secret is not available for the other programs started by MATLAB
    setenv('BST_WEB_SECRET', '');
    setenv('BST_WEB_PORT', '');
    % Start Brainstorm
    try
        Init(BrainstormHomeDir, BrainstormDbDir, TemplateName);
    catch ME
        disp(getReport(ME, 'extended', 'hyperlinks', 'off'));
        Send('failed', struct('message', CleanMessage(ME.message)));
        return;
    end
    Send('ready', struct());
    % Execute the commands of the browser
    Loop();
    % The gateway waits until the database is saved
    bst_exit();
    Send('closed', struct());
end


%% ===== START GATEWAY =====
function StartGateway(BrainstormHomeDir, BrainstormDbDir)
    % Node.js is needed
    [status, nodeVersion] = system('node --version');
    nodeNumber = sscanf(regexprep(nodeVersion, '.*v(\d+)\..*', '$1'), '%d', 1);
    if (status ~= 0) || isempty(nodeNumber) || (nodeNumber < 20)
        error(['The web interface needs Node.js, version 20 or more recent.' 10 'Install it from https://nodejs.org and start MATLAB again.']);
    end
    % The page is not in the source code: without it, the gateway stops, and its messages are not displayed here
    clientDir = fullfile(BrainstormHomeDir, 'web', 'client');
    if ~file_exist(fullfile(clientDir, 'dist', 'index.html'))
        if ispc
            cdCmd = 'cd /d';
        else
            cdCmd = 'cd';
        end
        error(['The page of the web interface is not built yet. This is needed only once, with an Internet connection.' 10 ...
            'Copy this line in MATLAB, wait until it is finished, and then type "brainstorm web" again:' 10 10 ...
            'system(''' cdCmd ' "' strrep(clientDir, '''', '''''') '" && npm ci && npm run build'');']);
    end
    if ispc
        matlabExe = fullfile(matlabroot, 'bin', 'matlab.exe');
    else
        matlabExe = fullfile(matlabroot, 'bin', 'matlab');
    end
    cmd = ['node "' fullfile(BrainstormHomeDir, 'web', 'gateway', 'src', 'main.js') '" --matlab "' matlabExe '"'];
    if isequal(BrainstormDbDir, 'local')
        cmd = [cmd ' --local'];
    end
    disp(['BST> Starting the web interface (Node.js ' strtrim(nodeVersion) ')...']);
    disp('BST> A page opens in your web browser. You can continue to use this MATLAB.');
    if ispc
        system(['start "Brainstorm" /min ' cmd]);
    else
        system([cmd ' > /dev/null 2>&1 &']);
    end
end


%% ===== INITIALIZE =====
function Init(BrainstormHomeDir, BrainstormDbDir, TemplateName)
    global GlobalData;
    if usejava('jvm')
        error('The web interface needs a MATLAB started without Java: matlab -nojvm');
    end
    % Web mode, see bst_isweb.m
    setappdata(0, 'BrainstormWeb', 1);
    % Replacements of the Java classes: must be before the other folders in the path
    % (isjava.m has the same name as a function of MATLAB)
    warning('off', 'MATLAB:dispatcher:nameConflict');
    addpath(fullfile(BrainstormHomeDir, 'web', 'nojava'));
    % Another Brainstorm may be open
    isOtherOpen = file_exist(fullfile(bst_get('BrainstormUserDir'), 'is_started.txt'));
    % Start without any window
    bst_startup(BrainstormHomeDir, -1, BrainstormDbDir, TemplateName);
    % First start: bst_startup.m asks for the database folder, and stops if there is no answer
    if isempty(bst_get('BrainstormDbDir'))
        error('No database folder was selected. Click on "Start again" to select it.');
    end
    % Keep one database explorer, that the browser can read
    bst_web_tree('Create');
    if isOtherOpen
        bst_web_ask('warning', ['Brainstorm may already be open in another window, or it was not closed correctly.' 10 10 ...
            'Do not modify the same database from two Brainstorm at the same time.'], 'Brainstorm already open');
    end
end


%% ===== CONNECTION =====
% USAGE:  Connection(t)
%         t = Connection()
function t = Connection(t)
    persistent tSave;
    if (nargin >= 1)
        tSave = t;
    end
    t = tSave;
end


%% ===== WRITE =====
% One line of JSON, and then the binary data
function Write(s, bin)
    t = Connection();
    if isempty(t)
        return;
    end
    line = [unicode2native(jsonencode(s), 'UTF-8'), uint8(10)];
    try
        write(t, line);
        % One by one: the arrays can be large, they are not copied
        for i = 1:length(bin)
            write(t, bin{i});
        end
    catch ME
        % A part of the message is missing: the gateway would read the next one as the end of this one.
        % Without connection, Loop() stops, the database is saved, and the browser can start MATLAB again.
        Connection([]);
        delete(t);
        rethrow(ME);
    end
end


%% ===== READ =====
% Wait for the next message of the gateway
function sMsg = Read()
    % The gateway sends a message every 5 seconds. After one minute without any message, it does not exist anymore.
    MAX_WAIT = 60;
    t = Connection();
    if isempty(t)
        error('BstWeb:NoGateway', 'The connection with the gateway is closed.');
    end
    tLast = tic;
    while true
        if (t.NumBytesAvailable > 0)
            sMsg = jsondecode(char(readline(t)));
            if ~strcmp(sMsg.command, 'ping')
                return;
            end
            tLast = tic;
        elseif (toc(tLast) > MAX_WAIT)
            error('BstWeb:NoGateway', 'The gateway does not answer.');
        else
            pause(0.002);
        end
    end
end


%% ===== LOOP =====
function Loop()
    global GlobalData;
    while ~IsQuitting()
        try
            sMsg = Read();
        catch
            % Connection closed
            return;
        end
        switch (sMsg.command)
            case 'quit'
                IsQuitting(1);
            case 'answer'
                % Late answer to a question that does not exist anymore: ignore
            case 'save'
                % Nothing to do since 30 seconds. db_save.m saves only every 10 minutes: the changes are lost if MATLAB is stopped.
                try
                    if any(GlobalData.DataBase.isProtocolModified)
                        db_save(1);
                    end
                catch ME
                    disp(getReport(ME, 'extended', 'hyperlinks', 'off'));
                end
                Send('saved', struct());
            otherwise
                Execute(sMsg);
        end
    end
end


%% ===== QUIT =====
% The request to quit may arrive during a question: the current command finishes first, then Brainstorm closes.
% USAGE:  IsQuitting(1)
%         isQuitting = IsQuitting()
function isQuitting = IsQuitting(newValue)
    persistent isSave;
    if (nargin >= 1)
        isSave = newValue;
        Send('closing', struct());
    end
    isQuitting = isequal(isSave, 1);
end


%% ===== EXECUTE COMMAND =====
function Execute(sMsg)
    % Commands that do not use the files or the figures of the protocol
    ANY_PROTOCOL = {'session.info', 'memory.unload', 'tree.get', 'tree.refresh', 'tree.mode', 'protocol.select', 'menu.main', ...
        'figure.close', 'figure.options', 'figure.uniform', 'colormap.get'};
    hFigs = allchild(0);
    try
        % Another page may have changed the protocol: the same names of files can exist in the two protocols
        if ~ismember(sMsg.command, ANY_PROTOCOL) && (~isfield(sMsg, 'context') || ~isequal(sMsg.context, bst_web_tree('GetContext')))
            error('BstWeb:OtherProtocol', 'The protocol was changed in another page. Nothing was done.');
        end
        [result, bin] = bst_web_commands(sMsg.command, sMsg.params);
        sAnswer.id     = sMsg.id;
        sAnswer.ok     = true;
        sAnswer.result = result;
        sAnswer.bytes  = sum(cellfun(@length, bin));
        Write(sAnswer, bin);
    catch ME
        disp(getReport(ME, 'extended', 'hyperlinks', 'off'));
        Progress('stop');
        sAnswer = struct();
        sAnswer.id    = sMsg.id;
        sAnswer.ok    = false;
        sAnswer.error = struct('message', CleanMessage(ME.message), 'identifier', ME.identifier);
        sAnswer.bytes = 0;
        Write(sAnswer, {});
    end
    CloseFigures(hFigs);
    % Tell the browser what changed
    bst_web_tree('SendChanges');
    bst_web_figure('SendChanges');
    bst_web_link('SendChanges');
end


%% ===== CLOSE MATLAB FIGURES =====
% Some functions draw in a figure of MATLAB (histogram, image of the noise covariance): nobody can see it here
function CloseFigures(hOld)
    hFigs = setdiff(allchild(0), hOld);
    for i = 1:length(hFigs)
        if ishghandle(hFigs(i), 'figure') && strcmpi(get(hFigs(i), 'Visible'), 'on')
            figName = get(hFigs(i), 'Name');
            delete(hFigs(i));
            if isempty(figName)
                NotAvailable('This figure');
            else
                NotAvailable(['"' figName '"']);
            end
        end
    end
end


%% ===== SEND EVENT =====
function Send(eventName, sEvent)
    sEvent.event = eventName;
    Write(sEvent, {});
end


%% ===== ASK QUESTION =====
% Wait for the answer. Returns [] if the user closed the question.
function answer = Ask(sQuestion)
    persistent iQuestion;
    if isempty(iQuestion)
        iQuestion = 0;
    end
    % No browser (tests): same as when the user closes the question
    if isempty(Connection())
        answer = [];
        return;
    end
    if IsQuitting()
        error('BstWeb:Quit', 'Brainstorm is closing.');
    end
    iQuestion = iQuestion + 1;
    sQuestion.id = iQuestion;
    Send('question', sQuestion);
    while true
        sMsg = Read();
        if strcmp(sMsg.command, 'quit')
            IsQuitting(1);
            error('BstWeb:Quit', 'Brainstorm is closing.');
        elseif strcmp(sMsg.command, 'answer') && isequal(sMsg.params.id, iQuestion)
            answer = sMsg.params.answer;
            return;
        end
    end
end


%% ===== PROGRESS BAR =====
% Same commands as bst_progress.m
function pBar = Progress(commandName, varargin)
    persistent sBar;
    persistent tLast;
    if isempty(sBar)
        sBar = struct('isVisible', false, 'title', '', 'text', '', 'start', 0, 'stop', 0, 'value', 0);
        tLast = tic;
    end
    pBar = [];
    isImportant = true;
    switch lower(commandName)
        case 'start'
            sBar.isVisible = true;
            sBar.title = varargin{1};
            sBar.text  = varargin{2};
            sBar.start = 0;
            sBar.stop  = 0;
            if (length(varargin) >= 4) && ~isempty(varargin{3}) && ~isempty(varargin{4})
                sBar.start = double(varargin{3});
                sBar.stop  = double(varargin{4});
            end
            sBar.value = sBar.start;
        case 'stop'
            if ~sBar.isVisible
                return;
            end
            sBar.isVisible = false;
        case 'show'
            sBar.isVisible = true;
        case 'hide'
            sBar.isVisible = false;
        case 'text'
            sBar.text = varargin{1};
        case 'inc'
            sBar.value  = min(sBar.stop, sBar.value + double(varargin{1}));
            isImportant = false;
        case 'set'
            sBar.value  = double(varargin{1});
            isImportant = false;
        case 'get'
            pBar = sBar.value;
            return;
        case 'isvisible'
            pBar = double(sBar.isVisible);
            return;
        case 'pos'
            pBar = 0;
            return;
        otherwise
            % Images: not displayed in the browser
            return;
    end
    % Not more than 10 updates per second
    if isImportant || (toc(tLast) > 0.1)
        tLast = tic;
        Send('progress', sBar);
    end
end


%% ===== ERROR MESSAGE =====
function Error(errTitle, errMsg, errDetails)
    Progress('stop');
    if ~strcmp(CleanMessage(errMsg), errMsg)
        NotAvailable('This window');
        return;
    elseif contains(errMsg, 'This figure is not available in the browser yet')
        NotAvailable('This figure');
        return;
    end
    Send('error', struct('title', errTitle, 'message', errMsg, 'details', errDetails));
end


%% ===== SHOW TEXT =====
function ShowText(wndTitle, wndText) %#ok<DEFNU>
    Send('text', struct('title', wndTitle, 'text', wndText));
end


%% ===== ADD ARRAY =====
% Large arrays are sent in binary after the JSON
% USAGE:  [desc, bin] = bst_web('AddArray', bin, values)
function [desc, bin] = AddArray(bin, values) %#ok<DEFNU>
    offset = sum(cellfun(@length, bin));
    desc = struct('binary', struct('type', class(values), 'size', size(values), 'offset', offset));
    bytes = typecast(values(:)', 'uint8');
    % Each array starts at a multiple of 8 bytes
    bin{end+1} = [bytes, zeros(1, mod(-length(bytes), 8), 'uint8')];
end


%% ===== ACTION NOT AVAILABLE =====
function NotAvailable(actionName)
    Progress('stop');
    Send('message', struct('level', 'info', 'title', 'Not in the browser yet', ...
        'message', [actionName ' is not available in the browser yet. Use Brainstorm on the desktop for this.']));
end


%% ===== CLEAN ERROR MESSAGE =====
% A window that is not available yet in the browser causes an error about Java
function errMsg = CleanMessage(errMsg)
    % Texts of R2024a (-nojvm) and R2026b. The name of a file can also contain "java."
    JavaErrors = ['Java class path|Java Virtual Machine|-nojvm startup option|Java user interfaces|execute Java code|OpenJDK|Creating dialog boxes that block|' ...
        '(resolve the name|function|or variable|or class|for class) [''"](javax?\.|java(Object|Method|Array)|org\.brainstorm\.|se\.datadosen\.|com\.(mathworks|jidesoft)\.)'];
    if ~isempty(regexp(errMsg, JavaErrors, 'once'))
        errMsg = 'This window is not available in the browser yet. Use Brainstorm on the desktop for this.';
    end
end
