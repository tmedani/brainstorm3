function varargout = bst_web_open(varargin)
% BST_WEB_OPEN: Where Brainstorm is already open: desktop version, web browser, or another computer.
%
% USAGE:  isStart = bst_web_open('AskDesktop')  : Start of the desktop version: message if a page is open in the web browser
%          isOpen = bst_web_open('IsOpen')      : True if a page is open with the same user folder
%          isOpen = bst_web_open('Open')        : Open this page again in the web browser
%          sStart = bst_web_open('ReadStart')   : Content of is_started.txt: .state = 'none', 'open', 'closed' (not correctly), 'unknown'
%             str = bst_web_open('StartText')   : Lines for is_started.txt: process that runs Brainstorm, and the others that are open
%          isKept = bst_web_open('RemoveStart', startFile) : End of this process. True if the file still shows other ones
%                   bst_web_open('ShowMessages', logFile) : Display the messages of the web version in this Command Window
%                   bst_web_open('HideMessages')
%
% DESCRIPTION:
%     web/gateway/src/open_file.js writes the address and the key of the page in .brainstorm/web_is_open.json.
%     The key is never displayed: the gateway gives a link that can be used only once.
%     The key is not sent: another program could use this port now. Same proofs as in open_file.js.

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
        pid  = regexp(str, '"pid":(\d+)', 'tokens', 'once');
        host = regexp(str, '"host":"([^"]*)"', 'tokens', 'once');
        address = ['http://127.0.0.1:' port{1}];
        % The computer stopped, or this folder is used by several computers: no need to wait for an answer
        if ~isequal(ShortName(host{1}), ShortName(GetHostName())) || isequal(IsRunning(str2double(pid{1}), 'node', ''), 0)
            return;
        end
        nonce = char(java.util.UUID.randomUUID().toString());
        jUrl = java.net.URL([address '/api/link']);
        jCon = jUrl.openConnection(java.net.Proxy.NO_PROXY);
        jCon.setConnectTimeout(1000);
        jCon.setReadTimeout(2000);
        jCon.setRequestMethod('POST');
        jCon.setRequestProperty('Content-Type', 'application/json');
        jCon.setDoOutput(true);
        jStream = jCon.getOutputStream();
        jStream.write(uint8(['{"nonce":"' nonce '","proof":"' GetProof(key{1}, ['ask:' nonce]) '"}']));
        jStream.close();
        jScanner = java.util.Scanner(jCon.getInputStream());
        answer = char(jScanner.useDelimiter('\A').next());
        code  = regexp(answer, '"code":"([0-9a-f]+)"', 'tokens', 'once');
        proof = regexp(answer, '"proof":"([0-9a-f]+)"', 'tokens', 'once');
        if strcmp(proof{1}, GetProof(key{1}, ['answer:' nonce ':' code{1}]))
            link = [address '/#open=' code{1}];
        end
    catch
        link = '';
    end
end

function str = GetProof(key, text)
    jMac = javax.crypto.Mac.getInstance('HmacSHA256');
    jMac.init(javax.crypto.spec.SecretKeySpec(uint8(key), 'HmacSHA256'));
    str = sprintf('%02x', typecast(jMac.doFinal(uint8(text)), 'uint8'));
end


%% ===== FILE IS_STARTED.TXT =====
function str = StartText() %#ok<DEFNU>
    if bst_isweb()
        name = 'web browser';
    else
        name = 'desktop version';
    end
    str = sprintf('Process: %d (%s)\n', feature('getpid'), name);
    str = [str, OthersText(OpenList())];
end

function str = OthersText(others)
    str = '';
    for i = 1:length(others)
        str = [str, sprintf('Also open: %d (%s) %s on %s\n', others(i).pid, others(i).name, others(i).date, others(i).host)]; %#ok<AGROW>
    end
end

% Other Brainstorm that were open when is_started.txt was read. On another computer: not older than one week, their end is not known
function list = OpenList(newList)
    persistent savedList;
    if (nargin > 0)
        savedList = newList;
    end
    list = savedList;
end

function isKept = RemoveStart(startFile) %#ok<DEFNU>
    isKept = false;
    try
        ReadStart();
        others = OpenList();
        if isempty(others)
            return;
        end
        % If something fails: the file stays as it is, it still shows the other ones
        isKept = true;
        str = [sprintf('Brainstorm started: %s\nHost: %s\nProcess: %d (%s)\n', others(1).date, others(1).host, others(1).pid, others(1).name), OthersText(others(2:end))];
        newFile = sprintf('%s.%d', startFile, feature('getpid'));
        fid = fopen(newFile, 'w');
        if (fid > 0)
            nBytes = fwrite(fid, str);
            if (fclose(fid) == 0) && (nBytes == length(str))
                movefile(newFile, startFile, 'f');
            else
                delete(newFile);
            end
        end
    catch
        % Without this information, the file is deleted, as before
    end
end

function sStart = ReadStart()
    % Called by bst_startup.m in the desktop version too: an error here must never stop the start of Brainstorm
    try
        sStart = ReadStartFile();
    catch ME
        disp(['BST> Could not read is_started.txt: ' ME.message]);
        sStart = struct('state', 'unknown', 'name', '', 'date', '', 'host', '', 'pid', 0);
        OpenList([]);
    end
end

function sStart = ReadStartFile()
    sStart = struct('state', 'none', 'name', '', 'date', '', 'host', '', 'pid', 0);
    OpenList([]);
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
    % Written by a version without the number of the process
    if isnan(sStart.pid)
        return;
    end
    thisHost = ShortName(GetHostName());
    host = ShortName(sStart.host);
    if isempty(host) || strcmp(host, 'unknown')
        host = thisHost;
    end
    list = struct('pid', sStart.pid, 'name', sStart.name, 'date', sStart.date, 'host', host);
    others = regexp(str, 'Also open: (\d+) \(([^)]*)\) ([^\r\n]*)', 'tokens');
    for i = 1:length(others)
        date = strtrim(others{i}{3});
        s = struct('pid', str2double(others{i}{1}), 'name', others{i}{2}, 'date', regexprep(date, ' on \S+$', ''), 'host', GetToken(date, ' on (\S+)$'));
        if isempty(s.host)
            s.host = host;
        end
        list(end+1) = s; %#ok<AGROW>
    end
    isHere = strcmp({list.host}, thisHost);
    isOn = NaN(1, length(list));
    isOn(isHere) = arrayfun(@(s)IsRunning(s.pid, 'matlab|brainstorm', s.date), list(isHere));
    isRecent = arrayfun(@(s)IsRecent(s.date), list);
    % This computer first
    OpenList([list(isOn == 1), list(~isHere & isRecent)]);
    if any(isOn == 1)
        sStart.state = 'open';
        iStart = find(isOn == 1, 1);
    elseif any(isnan(isOn))
        iStart = find(isnan(isOn), 1);
    else
        sStart.state = 'closed';
        return;
    end
    sStart.pid  = list(iStart).pid;
    sStart.name = list(iStart).name;
    sStart.date = list(iStart).date;
    if (iStart > 1)
        sStart.host = list(iStart).host;
    end
end

function isRecent = IsRecent(date)
    isRecent = false;
    try
        isRecent = (now - datenum(date) < 7);
    catch
        % Date in another language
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

% Another program can have the number of the one that stopped: other name, or it started after the date of the file
% OUTPUT: isOn : 1, 0, or NaN if the list of the programs is not available
function isOn = IsRunning(pid, pattern, startDate)
    if (pid == feature('getpid'))
        isOn = 0;
    elseif ispc
        [status, str] = system(sprintf('tasklist /NH /FI "PID eq %d"', pid));
        isOn = double(~isempty(regexpi(str, pattern, 'once')));
        if (status ~= 0)
            isOn = NaN;
        end
    else
        % Time since the start: [[days-]hours:]minutes:seconds
        [status, str] = system(sprintf('ps -p %d -o etime= -o command=', pid));
        if (status > 1)
            isOn = NaN;
            return;
        end
        isOn = double((status == 0) && ~isempty(regexpi(str, pattern, 'once')));
        t = sscanf(strrep(strrep(strtok(str), '-', ' '), ':', ' '), '%d')';
        if isOn && ~isempty(t) && ~isempty(startDate)
            t = [zeros(1, 4 - length(t)), t];
            try
                isOn = double(now - sum(t ./ [1, 24, 1440, 86400]) < datenum(startDate) + 2/1440);
            catch
                % Date in another language
            end
        end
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
