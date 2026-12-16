function varargout = bst_mcp(varargin)
% BST_MCP: Local MCP server (Model Context Protocol), to let an AI assistant execute code in the current Brainstorm session.
%
% USAGE:  [sServer, errMsg] = bst_mcp('Start', port=0)   % Start the server (port=0: select any free port)
%                             bst_mcp('Stop')            % Stop the server
%                   sServer = bst_mcp('GetServer')       % Get the active server, or [] if it is not running
%
% OUTPUT:
%    - sServer: Structure with the information needed by an MCP client
%       |- Url : Address of the server (transport: "streamable HTTP")
%       |- Key : Random key, to send in the HTTP header "Authorization: Bearer <Key>"
%
% NOTES:
%    - This server does not depend on the MCP client (Claude Code, Codex...), and only requires functions available
%      in the Matlab Runtime: no toolbox, no support package, no compiled Java class. It is designed to work
%      in the same way with the Matlab and the compiled versions of Brainstorm.
%    - SECURITY: A client with the key can execute any code with the rights of the user. The server is never started
%      automatically, accepts only connections from this computer, and the key changes every time it is started.
%    - The requests are processed by a Matlab timer: they wait while Matlab is busy.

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


%% =================================================================================
%  === SERVER ======================================================================
%  =================================================================================
%% ===== START =====
function [sServer, errMsg] = Start(port) %#ok<DEFNU>
    if (nargin < 1) || isempty(port)
        port = 0;
    end
    errMsg = '';
    % Already running
    sServer = GetServer();
    if ~isempty(sServer)
        return;
    end
    % Delete what is left of a previous server
    Stop();
    if (exist('jsondecode', 'builtin') ~= 5)
        errMsg = 'This feature requires Matlab 2016b or newer.';
        return;
    end
    jChannel = [];
    try
        % Accept only the connections from this computer
        jChannel = java.nio.channels.ServerSocketChannel.open();
        jSocket = jChannel.socket();
        jSocket.bind(java.net.InetSocketAddress(java.net.InetAddress.getByName('127.0.0.1'), port));
        jChannel.configureBlocking(false);
        % Random key
        key = [char(java.util.UUID.randomUUID()), char(java.util.UUID.randomUUID())];
        key(key == '-') = [];
        % Register server
        sServer = struct(...
            'Url',        sprintf('http://127.0.0.1:%d/mcp', jSocket.getLocalPort()), ...
            'Key',        key, ...
            'jChannel',   jChannel, ...
            'hTimer',     timer('Name', 'BstMcp', 'ExecutionMode', 'fixedSpacing', 'Period', 0.2, 'BusyMode', 'drop', ...
                                'ObjectVisibility', 'off', 'TimerFcn', @(h,ev)ProcessRequests()), ...
            'Clients',    repmat(struct('jChannel', [], 'Data', uint8([]), 'Time', []), 1, 0), ...
            'LastResult', 'No code was executed yet.');
        setappdata(0, 'BstMcpServer', sServer);
        start(sServer.hTimer);
    catch
        errMsg = ['Could not start the MCP server: ' 10 lasterr];
        sServer = [];
        if ~isempty(jChannel)
            jChannel.close();
        end
        Stop();
    end
end


%% ===== STOP =====
function Stop()
    sServer = getappdata(0, 'BstMcpServer');
    if isempty(sServer)
        return;
    end
    rmappdata(0, 'BstMcpServer');
    % Close connections
    sServer.jChannel.close();
    for i = 1:length(sServer.Clients)
        sServer.Clients(i).jChannel.close();
    end
    % Delete timer
    if isvalid(sServer.hTimer)
        stop(sServer.hTimer);
        delete(sServer.hTimer);
    end
end


%% ===== GET SERVER =====
function sServer = GetServer()
    sServer = getappdata(0, 'BstMcpServer');
    % The timer may have been deleted by the user
    if ~isempty(sServer) && ~(isvalid(sServer.hTimer) && strcmpi(sServer.hTimer.Running, 'on'))
        sServer = [];
    end
end


%% =================================================================================
%  === HTTP ========================================================================
%  =================================================================================
%% ===== PROCESS REQUESTS =====
% Timer callback: none of these operations wait for the clients, to avoid blocking Matlab
function ProcessRequests()
    MAX_CLIENTS = 20;
    MAX_SIZE    = 5e6;   % Bytes
    MAX_TIME    = 10;    % Seconds
    sServer = getappdata(0, 'BstMcpServer');
    if isempty(sServer)
        return;
    end
    try
        % Accept new connections
        while (length(sServer.Clients) < MAX_CLIENTS)
            jClient = sServer.jChannel.accept();
            if isempty(jClient)
                break;
            end
            jClient.configureBlocking(false);
            sServer.Clients(end+1) = struct('jChannel', jClient, 'Data', uint8([]), 'Time', tic);
        end
        % Read the available data
        sReady = {};
        isDone = false(1, length(sServer.Clients));
        for i = 1:length(sServer.Clients)
            [sServer.Clients(i).Data, isClosed] = ReadAvailable(sServer.Clients(i).jChannel, sServer.Clients(i).Data, MAX_SIZE);
            sRequest = ParseRequest(sServer.Clients(i).Data);
            if ~isempty(sRequest)
                sReady(end+1,:) = {sServer.Clients(i).jChannel, sRequest}; %#ok<AGROW>
                isDone(i) = true;
            elseif isClosed || (length(sServer.Clients(i).Data) > MAX_SIZE) || (toc(sServer.Clients(i).Time) > MAX_TIME)
                sServer.Clients(i).jChannel.close();
                isDone(i) = true;
            end
        end
        sServer.Clients(isDone) = [];
        setappdata(0, 'BstMcpServer', sServer);
    catch
        disp(['BST> MCP server: ' lasterr]);
        return;
    end
    % Answer to the complete requests. The executed code may stop the server: do not use sServer after this point
    for i = 1:size(sReady, 1)
        try
            AnswerRequest(sReady{i,1}, sReady{i,2}, sServer.Key, sServer.Url);
        catch
            disp(['BST> MCP server: ' lasterr]);
        end
        sReady{i,1}.close();
    end
end


%% ===== READ / WRITE =====
function [data, isClosed] = ReadAvailable(jClient, data, maxSize)
    isClosed = 0;
    jBuffer = java.nio.ByteBuffer.allocate(65536);
    while (length(data) <= maxSize)
        try
            n = jClient.read(jBuffer);
        catch
            n = -1;   % Connection reset by the client
        end
        if (n <= 0)
            isClosed = (n < 0);
            return;
        end
        bytes = jBuffer.array();
        data = [data, typecast(bytes(1:n)', 'uint8')]; %#ok<AGROW>
        jBuffer.clear();
    end
end

function WriteText(jClient, str)
    % Wait for the client if it does not read fast enough, but not forever
    jBuffer = java.nio.ByteBuffer.wrap(typecast(unicode2native(str, 'UTF-8'), 'int8'));
    tStart = tic;
    while jBuffer.hasRemaining() && (toc(tStart) < 5)
        if (jClient.write(jBuffer) == 0)
            java.lang.Thread.sleep(5);
        end
    end
end

function WriteResponse(jClient, status, body)
    WriteText(jClient, sprintf(['HTTP/1.1 %s\r\nContent-Type: application/json\r\nContent-Length: %d\r\n' ...
        'Allow: POST\r\nConnection: close\r\n\r\n%s'], status, length(unicode2native(body, 'UTF-8')), body));
end


%% ===== PARSE REQUEST =====
% Returns [] if the request is not complete
function sRequest = ParseRequest(data)
    sRequest = [];
    iEnd = strfind(char(data), char([13 10 13 10]));
    if isempty(iEnd)
        return;
    end
    strLines = str_split(char(data(1:iEnd(1)-1)), char([13 10]));
    firstLine = str_split(strLines{1}, ' ');
    headers = struct('host', '', 'origin', '', 'authorization', '', 'accept', '', 'content_length', '0');
    for i = 2:length(strLines)
        iSep = find(strLines{i} == ':', 1);
        if ~isempty(iSep)
            field = strrep(lower(strtrim(strLines{i}(1:iSep-1))), '-', '_');
            if isfield(headers, field)
                headers.(field) = strtrim(strLines{i}(iSep+1:end));
            end
        end
    end
    % Wait for the end of the body
    nBody = str2double(headers.content_length);
    body = data(iEnd(1)+4:end);
    if (length(body) < nBody)
        return;
    end
    sRequest = struct('Method', firstLine{1}, 'Headers', headers, 'Body', native2unicode(body, 'UTF-8'));
end


%% ===== ANSWER REQUEST =====
function AnswerRequest(jClient, sRequest, key, url)
    % Refuse the requests sent by web pages
    strHost = strrep(strrep(url, 'http://', ''), '/mcp', '');
    if ~isempty(sRequest.Headers.origin) || ~strcmp(sRequest.Headers.host, strHost)
        WriteResponse(jClient, '403 Forbidden', '{}');
        return;
    end
    % Check key
    if ~strcmp(sRequest.Headers.authorization, ['Bearer ' key])
        WriteResponse(jClient, '401 Unauthorized', '{}');
        return;
    end
    if ~strcmp(sRequest.Method, 'POST')
        WriteResponse(jClient, '405 Method Not Allowed', '{}');
        return;
    end
    % Decode message
    try
        msg = jsondecode(sRequest.Body);
    catch
        msg = [];
    end
    if ~isstruct(msg) || (length(msg) ~= 1) || ~isfield(msg, 'method') || ~ischar(msg.method)
        WriteResponse(jClient, '400 Bad Request', '{"jsonrpc":"2.0","id":null,"error":{"code":-32600,"message":"Invalid request"}}');
        return;
    end
    % Notification: no answer expected
    if ~isfield(msg, 'id')
        WriteResponse(jClient, '202 Accepted', '');
        return;
    end
    if ~isfield(msg, 'params') || ~isstruct(msg.params)
        msg.params = struct();
    end
    % Execution of code: send the headers immediately, so that the client knows that the request was received
    isStream = strcmp(msg.method, 'tools/call') && ~isempty(strfind(sRequest.Headers.accept, 'text/event-stream'));
    if isStream
        WriteText(jClient, sprintf('HTTP/1.1 200 OK\r\nContent-Type: text/event-stream\r\nCache-Control: no-cache\r\nConnection: close\r\n\r\n'));
    end
    % Process message
    answer = struct('jsonrpc', '2.0', 'id', msg.id);
    [result, sError] = ProcessMessage(msg.method, msg.params);
    if isempty(sError)
        answer.result = result;
    else
        answer.error = sError;
    end
    % Send answer
    if isStream
        WriteText(jClient, ['event: message' 10 'data: ' jsonencode(answer) 10 10]);
    else
        WriteResponse(jClient, '200 OK', jsonencode(answer));
    end
end


%% =================================================================================
%  === MCP =========================================================================
%  =================================================================================
%% ===== PROCESS MESSAGE =====
function [result, sError] = ProcessMessage(method, params)
    result = struct();
    sError = [];
    switch (method)
        case 'initialize'
            % Use the version of the protocol requested by the client, if it is supported
            protocol = '2025-06-18';
            if isfield(params, 'protocolVersion') && ismember(params.protocolVersion, {'2025-03-26', '2025-06-18', '2025-11-25'})
                protocol = params.protocolVersion;
            end
            bstVersion = bst_get('Version');
            result.protocolVersion = protocol;
            result.capabilities    = struct('tools', struct());
            result.serverInfo      = struct('name', 'brainstorm', 'version', bstVersion.Version);
            result.instructions    = 'Execute Matlab code in the Brainstorm session that the user has open.';
        case 'ping'
            % Empty result
        case 'tools/list'
            result.tools = GetTools();
        case 'tools/call'
            [txt, isError, sError] = CallTool(params);
            result.content = {struct('type', 'text', 'text', txt)};
            result.isError = isError;
        otherwise
            sError = struct('code', -32601, 'message', ['Method not found: ' method]);
    end
end


%% ===== GET TOOLS =====
function Tools = GetTools()
    descRun = ['Execute Matlab code in the Brainstorm session that the user has open, and return the text displayed in the command window. ' ...
               'The code runs in the base workspace, where the variables are kept between calls. ' ...
               'It must be a script: no function definition. Matlab is blocked until the end of the execution.'];
    if bst_iscompiled()
        descRun = [descRun ' This is the compiled version of Brainstorm: only the functions included in Brainstorm and ' ...
               'in the Matlab Runtime are available, and the source code of the functions cannot be read.'];
    end
    Tools = {...
        struct('name',        'run_code', ...
               'title',       'Run code in Brainstorm', ...
               'description', descRun, ...
               'inputSchema', struct('type', 'object', ...
                                     'properties', struct('code', struct('type', 'string', 'description', 'Matlab code to execute')), ...
                                     'required', {{'code'}}), ...
               'annotations', struct('readOnlyHint', false, 'destructiveHint', true, 'idempotentHint', false, 'openWorldHint', true)), ...
        struct('name',        'get_last_result', ...
               'title',       'Get the result of the last execution', ...
               'description', 'Return again the output of the last call to run_code. Use it if run_code was interrupted by a timeout, instead of executing the same code twice.', ...
               'inputSchema', struct('type', 'object', 'properties', struct()), ...
               'annotations', struct('readOnlyHint', true, 'openWorldHint', false))};
end


%% ===== CALL TOOL =====
function [txt, isError, sError] = CallTool(params)
    txt = '';
    isError = false;
    sError = [];
    if ~isfield(params, 'name')
        params.name = '';
    end
    switch (params.name)
        case 'run_code'
            if ~isfield(params, 'arguments') || ~isfield(params.arguments, 'code') || ~ischar(params.arguments.code)
                sError = struct('code', -32602, 'message', 'Missing argument: code');
                return;
            end
            % Do not interrupt the work of the user
            txt = GetBusyReason();
            if ~isempty(txt)
                isError = true;
                return;
            end
            [txt, isError] = RunCode(params.arguments.code);
            % Save result
            sServer = getappdata(0, 'BstMcpServer');
            if ~isempty(sServer)
                sServer.LastResult = txt;
                setappdata(0, 'BstMcpServer', sServer);
            end
        case 'get_last_result'
            sServer = getappdata(0, 'BstMcpServer');
            txt = sServer.LastResult;
        otherwise
            sError = struct('code', -32602, 'message', ['Unknown tool: ' params.name]);
    end
end


%% ===== GET BUSY REASON =====
% Matlab executes the timers when other functions are waiting or updating the display (pause, drawnow, waitfor...)
function reason = GetBusyReason()
    reason = '';
    fcnNames = GetInterrupted(dbstack());
    if ~isempty(fcnNames)
        reason = ['Not executed: Brainstorm is busy, or waiting for an answer of the user (function: ' fcnNames{1} '). Try again later.'];
    elseif bst_progress('isVisible')
        reason = ['Not executed: Brainstorm is busy (progress bar displayed). Try again later. ' ...
                  'If nothing is running, this progress bar was left open by an error: ask the user to close it.'];
    end
end

% Get the names of the functions interrupted by the timer
function fcnNames = GetInterrupted(stack)
    fcnNames = {stack.name};
    iTimer = find(strcmp(fcnNames, 'timercb'), 1);
    if isempty(iTimer)
        fcnNames = {};
        return;
    end
    fcnNames = fcnNames(iTimer+1:end);
    % Compiled version: bst_startup waits for the end of the program, ignore it and the functions that called it
    iStartup = find(strcmp(fcnNames, 'bst_startup'), 1);
    if ~isempty(iStartup)
        fcnNames = fcnNames(1:iStartup-1);
    end
end


%% ===== RUN CODE =====
function [txt, isError] = RunCode(code) %#ok<INUSD>
    MAX_LENGTH = 30000;
    % Let the user know what is executed
    disp(['BST> Assistant: Executing code:' 10 code]);
    % Execute code, and keep the text displayed before an error
    errMsg = '';
    txt = evalc('errMsg = EvalBase(code);');
    isError = ~isempty(errMsg);
    % The progress bar was not visible before
    if bst_progress('isVisible')
        bst_progress('stop');
    end
    % Remove the formatting of the command window
    txt = regexprep(txt, '<a href=[^>]*>|</a>|</?strong>|\x08', '');
    if (length(txt) > MAX_LENGTH)
        txt = ['[Output truncated: last ' num2str(MAX_LENGTH) ' characters]' 10 txt(end-MAX_LENGTH+1:end)];
    end
    txt = strtrim([txt 10 errMsg]);
    if isempty(txt)
        txt = 'Done (nothing displayed).';
    end
    disp(txt);
end

function errMsg = EvalBase(code)
    errMsg = '';
    try
        evalin('base', code);
    catch ME
        errMsg = ['ERROR: ' ME.message];
        % Add the functions where the error occurred
        for i = 1:length(ME.stack)
            if strcmp(ME.stack(i).name, 'EvalBase')
                break;
            end
            errMsg = [errMsg, 10, sprintf('  In %s (line %d)', ME.stack(i).name, ME.stack(i).line)]; %#ok<AGROW>
        end
        errMsg = regexprep(errMsg, '<a href=[^>]*>|</a>', '');
    end
end
