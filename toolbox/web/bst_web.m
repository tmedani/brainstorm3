function varargout = bst_web( varargin )
% BST_WEB: Interface of Brainstorm in a web browser: connection between MATLAB and the gateway.
%
% USAGE:  bst_web('Start', BrainstormHomeDir, BrainstormDbDir, TemplateName) : Open the interface in the web browser
%         bst_web('Init',  BrainstormHomeDir, BrainstormDbDir, TemplateName) : Prepare this MATLAB, without the gateway (for the tests)
%         bst_web('Send', eventName, sEvent)                                 : Send an event to the browser
%         bst_web('SendBinary', eventName, sEvent, bin)                      : Same with large arrays, see AddArray
%         bst_web('Wait', isDone)                                            : Execute the commands of the browser until isDone() is true
%         bst_web('Progress', commandName, ...)                              : Progress bar, see bst_progress.m
%         bst_web('Error', errTitle, errMsg, errDetails)                     : Error message, see bst_error.m
%         bst_web('ShowText', wndTitle, wndText)                            : Long text, see view_text.m
%         bst_web('NotAvailable', actionName)                                : Say that an action exists only on the desktop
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
    % Execute the commands of the browser, until the user quits
    Loop();
    while ~CloseBrainstorm()
        Loop();
        % Without connection, nobody can solve the problem: save what is possible, and stop
        if isempty(Connection())
            if ~CloseBrainstorm()
                SaveDatabase();
            end
            break;
        end
    end
    % Reset: the next start is a first start
    DbFile = ResetFile();
    if ~isempty(DbFile) && file_exist(DbFile)
        delete(DbFile);
    end
    Send('closed', struct());
end


%% ===== RESET =====
% Same as "brainstorm reset", for the current preferences: Brainstorm closes, and then its preferences are deleted
function Reset() %#ok<DEFNU>
    ResetFile(bst_get('BrainstormDbFile'));
    IsQuitting(1);
end

function DbFile = ResetFile(newFile)
    persistent DbFileSave;
    if (nargin >= 1)
        DbFileSave = newFile;
    end
    DbFile = DbFileSave;
end


%% ===== CLOSE BRAINSTORM =====
% The questions are possible again: "Save modifications?". The gateway answers when no page is open anymore.
% OUTPUT: isClosed : False if the user canceled, or if an error stopped the closing before the end
function isClosed = CloseBrainstorm()
    IsQuitting(0);
    IsClosing(1);
    try
        % bst_exit.m also saves, but it cannot be canceled anymore: all the questions are before.
        % The second time: the events and channels that were saved with the first question
        isClosed = ~bst_web_sync('Solve', 1) && ConfirmSave() && ~isequal(bst_memory('UnloadAll', 'Forced'), 1) && ConfirmSave() && Exit();
    catch ME
        disp(getReport(ME, 'extended', 'hyperlinks', 'off'));
        % Too late to continue: save at least the database
        isClosed = ~isappdata(0, 'BrainstormRunning');
        if isClosed
            LastSave();
        else
            Error('Quit', ['Brainstorm could not be closed: ' CleanMessage(ME.message)], '');
        end
    end
    IsClosing(0);
    if ~isClosed
        bst_web_sync('Final', 0);
        ResetFile([]);
        Send('open', struct());
        SendChanges();
    end
end


% bst_exit.m saves again, and then forgets everything without checking the files.
% The protocols were just saved and checked by ConfirmSave(): they are not written again. The preferences are checked after.
function isClosed = Exit()
    bst_web_sync('Final', 1);
    isClosed = (bst_exit() ~= -1);
    if isClosed
        bst_web_sync('CheckExit');
    end
end


% bst_exit.m stopped before its end: it cannot be canceled anymore
function LastSave()
    bst_web_sync('Final', 0);
    errMsg = SaveDatabase();
    while ~isempty(errMsg) && strcmp(bst_web_ask('question', [errMsg 10 10 'Brainstorm closes now. Correct the problem and try again, or close: ' ...
            'the last changes of the list of files are then lost, the files stay in the folder.'], 'Database not saved', {'Try again', 'Close'}, 'Close'), 'Try again')
        errMsg = SaveDatabase();
    end
end


% True while Brainstorm closes: without any page and without gateway, the questions have a default answer
function isClosing = IsClosing(newValue)
    persistent isSave;
    if (nargin >= 1)
        isSave = newValue;
    end
    isClosing = isequal(isSave, 1);
end


%% ===== SAVE DATABASE =====
% db_save.m does not return the errors: disk full, folder that is not available anymore...
% OUTPUT: errMsg : Empty if all the lists of files are on the disk
function errMsg = SaveDatabase()
    errMsg = '';
    try
        db_save(1);
        names = bst_web_sync('GetNotSaved');
    catch ME
        disp(getReport(ME, 'extended', 'hyperlinks', 'off'));
        names = {'preferences'};
    end
    if ~isempty(names)
        errMsg = ['The database could not be saved: ' strjoin(names, ', ') '.' 10 'Check the free space on the disk, and the permissions of the folder of the database.'];
    end
end

% Before closing: the user can correct the problem first
function isOk = ConfirmSave()
    errMsg = SaveDatabase();
    isOk = isempty(errMsg) || isequal('Close', java_dialog('question', ...
        [errMsg 10 10 'If you close Brainstorm now, the last changes of the list of files are lost. The files are still in the folder: ' ...
        'right-click on the protocol > Reload displays them again.'], 'Database not saved', [], {'Cancel', 'Close'}, 'Close'));
end


%% ===== START GATEWAY =====
function StartGateway(BrainstormHomeDir, BrainstormDbDir)
    % Only one web version at a time: opens its page again
    if bst_web_open('Open')
        return;
    end
    % Node.js is needed
    [status, nodeVersion] = system('node --version');
    nodeNumber = sscanf(regexprep(nodeVersion, '.*v(\d+)\..*', '$1'), '%d', 1);
    if (status ~= 0) || isempty(nodeNumber) || (nodeNumber < 20)
        error(['The web interface needs Node.js, version 20 or more recent.' 10 'Install it from https://nodejs.org and start MATLAB again.']);
    end
    gatewayDir = fullfile(BrainstormHomeDir, 'web', 'gateway', 'src');
    % The command window of Windows replaces %NAME% in the names of the folders
    if ispc && any(~cellfun(@isempty, regexp({BrainstormHomeDir, bst_get('UserDir'), matlabroot}, '%[^%]+%', 'once')))
        error('The web interface cannot start: the name of a folder contains two characters "%". Rename this folder.');
    end
    % First start, or new version of the source code: build the page. Done here, because the messages of the gateway are not displayed.
    if (system(['node ' Quote(fullfile(gatewayDir, 'build_page.js'))]) ~= 0)
        error('The web interface cannot start: read the message above.');
    end
    if ispc
        matlabExe = fullfile(matlabroot, 'bin', 'matlab.exe');
    else
        matlabExe = fullfile(matlabroot, 'bin', 'matlab');
    end
    % Same user folder as in this MATLAB
    cmd = ['node ' Quote(fullfile(gatewayDir, 'main.js')) ' --background --home ' Quote(bst_get('UserDir')) ' --matlab ' Quote(matlabExe)];
    if isequal(BrainstormDbDir, 'local')
        cmd = [cmd ' --local'];
    end
    disp(['BST> Starting the web interface (Node.js ' strtrim(nodeVersion) ')...']);
    disp('BST> A page opens in your web browser. You can continue to use this MATLAB.');
    if ispc
        system(['start "Brainstorm" /min ' cmd]);
    else
        % The file contains the key of the page: only for the user
        logFile = fullfile(bst_get('BrainstormUserDir'), 'web_messages.log');
        if exist(logFile, 'file')
            delete(logFile);
        end
        system(['(umask 077; : > ' Quote(logFile) '); ' cmd ' > ' Quote(logFile) ' 2>&1 &']);
        disp('BST> The messages of the web version are displayed here. To hide them: bst_web_open(''HideMessages'')');
        bst_web_open('ShowMessages', logFile);
    end
end


% Name of a file in a command of the system: spaces, $, quotes
function str = Quote(str)
    if ispc
        str = ['"' str '"'];
    else
        str = ['''' strrep(str, '''', '''\''''') ''''];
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
    % Replacements of the graphics functions of MATLAB: the figures are displayed by the browser
    addpath(fullfile(BrainstormHomeDir, 'web', 'graphics'));
    % Another Brainstorm may be open
    if ~bst_web_sync('AskStart')
        error('Brainstorm was not started: it is already open in another window.');
    end
    % Protocols that could not be saved in their folder the last time
    bst_web_sync('ReadRecovery');
    % Start without any window
    bst_startup(BrainstormHomeDir, -1, BrainstormDbDir, TemplateName);
    % First start: bst_startup.m asks for the database folder, and stops if there is no answer
    if isempty(bst_get('BrainstormDbDir'))
        error('No database folder was selected. Click on "Start again" to select it.');
    end
    % Keep one database explorer, that the browser can read
    bst_web_tree('Create');
    % Time, frequencies and tools
    bst_web_main('Create');
    % To detect the changes of another Brainstorm
    bst_web_sync('Update');
    bst_web_sync('Recover');
    bst_web_sync('AskReload');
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
    % During a large message, the function write() of MATLAB calls drawnow, which can send the changes of the figures:
    % the second message waits for the end of the first one
    if IsWriting()
        IsWriting(1, [{line}, bin(:)']);
        return;
    end
    % Error, or MATLAB interrupted: see StopWriting()
    cleanup = onCleanup(@()StopWriting(t)); %#ok<NASGU>
    IsWriting(1, {});
    write(t, line);
    % The small arrays together: a graph has thousands of lines, and each call of write() is slow.
    % The large ones one by one: they are not copied
    n = cellfun('length', bin);
    i = 1;
    while (i <= length(bin))
        iEnd  = i;
        total = n(i);
        while (iEnd < length(bin)) && (total + n(iEnd + 1) <= 2^20)
            iEnd  = iEnd + 1;
            total = total + n(iEnd);
        end
        if (iEnd == i)
            write(t, bin{i});
        else
            write(t, [bin{i:iEnd}]);
        end
        i = iEnd + 1;
    end
    % Messages that waited
    next = IsWriting(1);
    while ~isempty(next)
        for i = 1:length(next)
            write(t, next{i});
        end
        next = IsWriting(1);
    end
    IsWriting(0);
end

function StopWriting(t)
    if IsWriting()
        % A part of the message is missing: the gateway would read the next one as the end of this one.
        % Without connection, Loop() stops, the database is saved, and the browser can start MATLAB again.
        IsWriting(0);
        Connection([]);
        delete(t);
    end
end


% USAGE:  isWriting = IsWriting()
%         IsWriting(1, data) : Start of a message, or data to write after it
%         data = IsWriting(1): Get the data that waits
%         IsWriting(0)       : End
function res = IsWriting(newValue, data)
    persistent isWriting;
    persistent waiting;
    res = isequal(isWriting, 1);
    if (nargin == 1)
        res = waiting;
        waiting = {};
        isWriting = newValue;
    elseif (nargin == 2)
        isWriting = newValue;
        waiting = [waiting, data];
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
    tPass = tic;
    while true
        % One pass of this loop takes a few milliseconds. A longer pass: the computer was asleep, or this process was stopped.
        % The gateway was stopped too, and had no chance to send its messages: wait again from now
        if (toc(tPass) > 10)
            tLast = tic;
        end
        tPass = tic;
        if (t.NumBytesAvailable > 0)
            sMsg = jsondecode(char(readline(t)));
            if ~strcmp(sMsg.command, 'ping')
                return;
            end
            tLast = tic;
        elseif (toc(tLast) > MAX_WAIT)
            % The computer may have slept during this pass: wait again from now
            if (toc(tPass) > 10)
                tLast = tic;
                tPass = tic;
                continue;
            end
            Connection([]);
            delete(t);
            error('BstWeb:NoGateway', 'The gateway does not answer.');
        else
            pause(0.002);
        end
    end
end


%% ===== LOOP =====
function Loop()
    global GlobalData;
    lastError = '';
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
                errMsg = '';
                try
                    if any(GlobalData.DataBase.isProtocolModified) || bst_web_sync('IsDbChanged')
                        errMsg = SaveDatabase();
                    end
                    % Protocols saved by another Brainstorm
                    bst_web_sync('Solve', 0);
                    SendChanges();
                catch ME
                    disp(getReport(ME, 'extended', 'hyperlinks', 'off'));
                    if isempty(errMsg)
                        errMsg = ['The database could not be saved: ' CleanMessage(ME.message)];
                    end
                end
                % The gateway asks again later. Only one message for the same problem
                if ~isempty(errMsg) && ~isequal(errMsg, lastError)
                    Error('Database', errMsg, '');
                end
                lastError = errMsg;
                Send('saved', struct('isOk', isempty(errMsg)));
            otherwise
                Execute(sMsg);
        end
    end
end


%% ===== QUIT =====
% The request to quit may arrive during a question: the current command finishes first, then Brainstorm closes.
% USAGE:  IsQuitting(1)  : The gateway asks to quit
%         IsQuitting(0)  : The current command is finished
%         isQuitting = IsQuitting()
function isQuitting = IsQuitting(newValue)
    persistent isSave;
    if (nargin >= 1)
        isSave = newValue;
        if isSave
            Send('closing', struct());
        end
    end
    isQuitting = isequal(isSave, 1);
end


%% ===== WAIT =====
% The function that calls this waits for something (closing of a window, position in the MRI...), the user can continue to work.
% INPUT:  isDone : Function that returns true when the wait is over
function Wait(isDone) %#ok<DEFNU>
    % No browser: nobody can answer. See web/tests/matlab/test_menus.m
    if isempty(Connection())
        fcnTest = builtin('getappdata', groot, 'TestWait');
        if ~isempty(fcnTest)
            fcnTest(isDone);
        end
        return;
    end
    % The page waits for the end of the current command: answer now
    Answer(struct(), {});
    SendChanges();
    while ~isDone()
        if IsQuitting()
            error('BstWeb:Quit', 'Brainstorm is closing.');
        end
        sMsg = Read();
        switch (sMsg.command)
            case 'quit'
                IsQuitting(1);
            case 'answer'
                % Late answer: ignore
            case 'save'
                % Not now: the gateway asks again later
                Send('saved', struct('isOk', false));
            otherwise
                Execute(sMsg);
        end
    end
end


%% ===== ANSWER =====
% Answer to the current command. Only once: bst_web('Wait') answers before the end of the command.
% USAGE:  Answer(id)            : Start of a command
%         Answer(result, bin)   : Result
%         Answer(errStruct, {}, 0)
function isSent = Answer(result, bin, isOk)
    persistent idCommand;
    isSent = false;
    if (nargin == 1)
        idCommand = result;
        return;
    elseif isempty(idCommand)
        return;
    end
    s.id = idCommand;
    idCommand = [];
    if (nargin < 3) || isOk
        s.ok     = true;
        s.result = result;
    else
        s.ok    = false;
        s.error = result;
    end
    s.bytes = sum(cellfun(@length, bin));
    Write(s, bin);
    isSent = true;
end


%% ===== SEND CHANGES =====
% Tell the browser what changed
function SendChanges()
    bst_web_panel('RunQueue');
    bst_web_tree('SendChanges');
    bst_web_draw('Flush');
end


%% ===== EXECUTE COMMAND =====
function Execute(sMsg)
    % Commands that do not use the files or the figures of the protocol
    ANY_PROTOCOL = {'session.info', 'memory.unload', 'tree.get', 'tree.refresh', 'tree.mode', 'protocol.select', 'menu.main', ...
        'draw.get', 'draw.event', 'panel.event', 'panel.tabs'};
    Answer(sMsg.id);
    bst_web_tree('SendSnapshot', 1);
    try
        % Another page may have changed the protocol: the same names of files can exist in the two protocols
        if ~ismember(sMsg.command, ANY_PROTOCOL) && (~isfield(sMsg, 'context') || ~isequal(sMsg.context, bst_web_tree('GetContext')))
            error('BstWeb:OtherProtocol', 'The protocol was changed in another page. Nothing was done.');
        end
        [result, bin] = bst_web_commands(sMsg.command, sMsg.params);
        Answer(result, bin);
    catch ME
        disp(getReport(ME, 'extended', 'hyperlinks', 'off'));
        Progress('stop');
        sError = struct('message', CleanMessage(ME.message), 'identifier', ME.identifier);
        if ~Answer(sError, {}, 0) && ~strcmp(ME.identifier, 'BstWeb:Quit')
            % The page already received an answer, see Wait()
            Error('Brainstorm', sError.message, '');
        end
    end
    try
        SendChanges();
        bst_web_sync('Update');
    catch ME
        disp(getReport(ME, 'extended', 'hyperlinks', 'off'));
        if isempty(Connection())
            return;
        end
        Error('Brainstorm', CleanMessage(ME.message), '');
    end
end


%% ===== SEND EVENT =====
function Send(eventName, sEvent)
    sEvent.event = eventName;
    Write(sEvent, {});
end


% Same with large arrays
function SendBinary(eventName, sEvent, bin) %#ok<DEFNU>
    sEvent.event = eventName;
    sEvent.bytes = sum(cellfun(@length, bin));
    Write(sEvent, bin);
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
        % The gateway stopped: the work of the user is saved
        if IsClosing()
            if isfield(sQuestion, 'noAnswer')
                answer = sQuestion.noAnswer;
            elseif isfield(sQuestion, 'default')
                answer = sQuestion.default;
            end
        end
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
        elseif strcmp(sMsg.command, 'save')
            % Not now: the gateway asks again later
            Send('saved', struct('isOk', false));
        elseif (sMsg.id > 0)
            % Command sent just before the question: the page sends it again after the answer
            Write(struct('id', sMsg.id, 'ok', false, 'error', struct('message', 'MATLAB waits for an answer.', 'identifier', 'BstWeb:Wait'), 'bytes', 0), {});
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
        bst_web_tree('SendSnapshot');
    end
end


%% ===== ERROR MESSAGE =====
function Error(errTitle, errMsg, errDetails)
    Progress('stop');
    if ~strcmp(CleanMessage(errMsg), errMsg)
        NotAvailable('This window');
        return;
    end
    Send('error', struct('title', errTitle, 'message', errMsg, 'details', errDetails));
end


%% ===== SHOW TEXT =====
function ShowText(wndTitle, wndText) %#ok<DEFNU>
    Send('text', struct('title', wndTitle, 'text', wndText));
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
