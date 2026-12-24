function varargout = bst_web_open(varargin)
% BST_WEB_OPEN: Where Brainstorm is already open: desktop version, web browser, or another computer.
%
% USAGE:  isStart = bst_web_open('AskDesktop')  : Start of the desktop version: message if a page is open in the web browser
%          isOpen = bst_web_open('IsOpen')      : True if a page is open with the same user folder
%          isOpen = bst_web_open('Open')        : Open this page again in the web browser
%          sStart = bst_web_open('ReadStart')   : Content of is_started.txt: .state = 'none', 'open', 'closed' (not correctly), 'unknown'
%             str = bst_web_open('StartText')   : Line for is_started.txt: process that runs Brainstorm
%                   bst_web_open('ShowMessages', logFile) : Display the messages of the web version in this Command Window
%                   bst_web_open('HideMessages')
%
% DESCRIPTION:
%     web/gateway/src/open_file.js writes the address and the key of the page in .brainstorm/web_is_open.json.
%     The key is never displayed: the gateway gives a link that can be used only once.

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


%% ===== DESKTOP VERSION =====
function isStart = AskDesktop() %#ok<DEFNU>
    isStart = 1;
    [link, address] = GetLink();
    if isempty(link)
        return;
    end
    msg = ['Be careful: this database is already open in your web browser.' 10 address];
    % No window for the questions
    if (bst_get('GuiLevel') ~= 1)
        disp(['BST> ' strrep(msg, 10, [10 'BST> '])]);
        return;
    end
    res = java_dialog('question', [msg 10 10 ...
        'The desktop version and the web browser do not see the changes of each other:' 10 ...
        'the last one that saves a protocol replaces its list of files.' 10 10 ...
        'You can continue in the web browser, or start here and work on another protocol.' 10 10], ...
        'Brainstorm already open', [], {'Open the page', 'Start anyway', 'Cancel'}, 'Open the page');
    isStart = isequal(res, 'Start anyway');
    if isequal(res, 'Open the page')
        Open();
    end
    if ~isStart
        disp('BST> Brainstorm was not started: it is already open in the web browser.');
    end
end


%% ===== PAGE IN THE WEB BROWSER =====
function isOpen = IsOpen() %#ok<DEFNU>
    isOpen = ~isempty(GetLink());
end

function isOpen = Open()
    [link, address] = GetLink();
    isOpen = ~isempty(link);
    if isOpen
        disp(['BST> Brainstorm is open in the web browser: ' address]);
        web(link, '-browser');
    end
end

% The page answers only if it is really open: the file stays when the computer stops
% OUTPUT: link    : Opens the page, only once. Empty if there is no page
%         address : To display it
function [link, address] = GetLink()
    link    = '';
    address = '';
    openFile = fullfile(bst_get('BrainstormUserDir'), 'web_is_open.json');
    if ~exist(openFile, 'file') || ~usejava('jvm')
        return;
    end
    try
        str  = fileread(openFile);
        port = regexp(str, '"port":(\d+)', 'tokens', 'once');
        key  = regexp(str, '"key":"([0-9a-f]+)"', 'tokens', 'once');
        address = ['http://127.0.0.1:' port{1}];
        jUrl = java.net.URL([address '/api/link']);
        jCon = jUrl.openConnection(java.net.Proxy.NO_PROXY);
        jCon.setConnectTimeout(1000);
        jCon.setReadTimeout(2000);
        jCon.setRequestMethod('POST');
        jCon.setRequestProperty('Content-Type', 'application/json');
        jCon.setRequestProperty('X-Brainstorm-Key', key{1});
        jCon.setDoOutput(true);
        jStream = jCon.getOutputStream();
        jStream.write(uint8('{}'));
        jStream.close();
        jScanner = java.util.Scanner(jCon.getInputStream());
        code = regexp(char(jScanner.useDelimiter('\A').next()), '"code":"([0-9a-f]+)"', 'tokens', 'once');
        link = [address '/#open=' code{1}];
    catch
        link = '';
    end
end


%% ===== FILE IS_STARTED.TXT =====
function str = StartText() %#ok<DEFNU>
    if bst_isweb()
        name = 'web browser';
    else
        name = 'desktop version';
    end
    str = sprintf('Process: %d (%s)\n', feature('getpid'), name);
end

function sStart = ReadStart() %#ok<DEFNU>
    sStart = struct('state', 'none', 'name', '', 'date', '', 'host', '', 'pid', 0);
    startFile = fullfile(bst_get('BrainstormUserDir'), 'is_started.txt');
    if ~exist(startFile, 'file')
        return;
    end
    sStart.state = 'unknown';
    try
        str = fileread(startFile);
    catch
        return;
    end
    sStart.date = GetToken(str, 'Brainstorm started: ([^\r\n]*)');
    sStart.host = GetToken(str, 'Host: (\S+)');
    sStart.name = GetToken(str, 'Process: \d+ \(([^)]*)\)');
    sStart.pid  = str2double(GetToken(str, 'Process: (\d+)'));
    % Written by a version without the number of the process, or by another computer
    if isnan(sStart.pid) || (~isempty(sStart.host) && ~strcmpi(sStart.host, 'Unknown') && ~isequal(ShortName(sStart.host), ShortName(GetHostName())))
        return;
    end
    if IsRunning(sStart.pid)
        sStart.state = 'open';
    else
        sStart.state = 'closed';
    end
end

function str = GetToken(str, pattern)
    res = regexp(str, pattern, 'tokens', 'once');
    if isempty(res)
        str = '';
    else
        str = strtrim(res{1});
    end
end

function name = GetHostName()
    [status, name] = system('hostname');
    name = strtrim(name);
    if (status ~= 0) || isempty(name)
        name = 'Unknown';
    end
end

% Without the domain
function name = ShortName(name)
    name = lower(strtok(strtrim(name), '.'));
end

% Another program can have the number of a MATLAB that stopped
function isOn = IsRunning(pid)
    if (pid == feature('getpid'))
        isOn = false;
    elseif ispc
        [status, str] = system(sprintf('tasklist /NH /FI "PID eq %d"', pid)); %#ok<ASGLU>
        isOn = ~isempty(regexpi(str, 'matlab|brainstorm', 'once'));
    else
        [status, str] = system(sprintf('ps -p %d -o command=', pid));
        isOn = (status == 0) && ~isempty(regexpi(str, 'matlab|brainstorm', 'once'));
    end
end


%% ===== MESSAGES =====
% The web version runs in another MATLAB, without window: its messages are read from a file, every second
function ShowMessages(logFile) %#ok<DEFNU>
    HideMessages();
    t = timer('Name', 'BrainstormWebMessages', 'ExecutionMode', 'fixedSpacing', 'Period', 1, 'BusyMode', 'drop', ...
        'UserData', 0, 'TimerFcn', @(h,ev)ReadMessages(h, logFile));
    start(t);
end

function HideMessages()
    t = timerfindall('Name', 'BrainstormWebMessages');
    if ~isempty(t)
        stop(t);
        delete(t);
    end
end

function ReadMessages(t, logFile)
    fid = fopen(logFile, 'r');
    if (fid < 0)
        stop(t);
        return;
    end
    fseek(fid, t.UserData, 'bof');
    bytes = fread(fid, [1, Inf], '*uint8');
    fclose(fid);
    % Only complete lines: a character can be written in two parts
    iEnd = find(bytes == 10, 1, 'last');
    if isempty(iEnd)
        return;
    end
    t.UserData = t.UserData + iEnd;
    str = native2unicode(bytes(1:iEnd), 'UTF-8');
    fprintf('%s', str);
    if ~isempty(regexp(str, '(^|\n)Brainstorm is closed\.\r?\n', 'once'))
        stop(t);
    end
end
