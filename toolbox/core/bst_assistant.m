function varargout = bst_assistant(varargin)
% BST_ASSISTANT: Run an AI command line assistant (Claude Code or Codex) installed on the computer, in a dedicated workspace.
%
% USAGE:  WorkDir = bst_assistant('GetWorkspace')                          % Create and update <BrainstormUserDir>/assistant_workspace
%             Cli = bst_assistant('FindCli')                               % Find the program to run: selected by the user (bst_get('AssistantCli')), or the first installed: claude, codex, codex_local, gemini, copilot
%          sCli = bst_assistant('FindAllCli')                              % Find all the programs installed: array of structures, or [] if none
%          sModes = bst_assistant('GetConnectModes')                       % Options to let the program execute code in this Matlab session
%  [sConnect, msg] = bst_assistant('Connect', mode)                        % Select an option: 'brainstorm', 'matlab'
%                    bst_assistant('Disconnect')
%        sConnect = bst_assistant('GetConnection')                         % Get the current option, or [] if not connected
%             Cli = bst_assistant('ConnectCli', Cli, sConnect)             % Add the connection to the command line of the program
%             Cli = bst_assistant('SetView', Cli, view, SessionId, isResume) % Set the command line for the 'chat' or 'terminal' view
%             Cli = bst_assistant('SetModel', Cli)                         % Add the model, effort and mode selected by the user to the command line
%          sProgs = bst_assistant('GetPrograms')                          % All the programs supported, installed or not: Claude Code, Codex, Codex with a local model, Gemini CLI, Copilot CLI
%         Servers = bst_assistant('GetAcpServers', sConnect)              % Connection sent in the messages of the chat, for Gemini CLI and Copilot CLI
%          Models = bst_assistant('GetModels', CliName, LocalProvider='')  % Models proposed in the menu of the chat: {name, label; ...}
%         Efforts = bst_assistant('GetEfforts', CliName)                   % Efforts proposed in the menu of the chat: {name, label; ...}
%           Modes = bst_assistant('GetModes', CliName)                     % Modes proposed in the menu of the chat: {name, label, short, description; ...}
%          effort = bst_assistant('GetEffort', CliName)                    % Effort selected by the user, or '' (default)
%            mode = bst_assistant('GetMode', CliName)                      % Mode selected by the user, or '' (default)
%           model = bst_assistant('GetLocalDefaultModel', LocalProvider)  % Default local model of Codex: 'ollama', 'lmstudio'
%        sSession = bst_assistant('FindSession', CliName, SessionId, minTime) % Find the file where the program saved a conversation
%     [isOk, msg] = bst_assistant('IsTerminalSupported')                   % Check if the embedded terminal can be used
%     [isOk, msg] = bst_assistant('InstallTerminal', isInteractive=1)      % Download the Java libraries of the embedded terminal
%  [jEngine, msg] = bst_assistant('CreateEngine', view)                    % Load the chat (java/bst_chat.js) or the terminal (java/bst_terminal.js)
%          errMsg = bst_assistant('SignIn', Cli, WorkDir)                  % Open the sign in procedure of the program in a system terminal
%          errMsg = bst_assistant('OpenSystemTerminal', Cli, WorkDir)      % Run the program in a system terminal
%
% The interface is in panel_assistant.m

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


%% ===== GET WORKSPACE =====
% The instructions are in AGENTS.md (read by Codex), and CLAUDE.md only refers to it (read by Claude Code).
% In AGENTS.md, only the block between the two markers is updated: the notes added by the user are never modified.
function WorkDir = GetWorkspace() %#ok<DEFNU>
    WorkDir = bst_get('UserAssistantDir');
    blockStart = '<!-- BRAINSTORM: START (updated automatically, add your notes outside of this block) -->';
    blockStop  = '<!-- BRAINSTORM: STOP -->';
    % Read template
    TemplateFile = bst_fullfile(bst_get('BrainstormDocDir'), 'assistant', 'AGENTS.md');
    bstVersion = bst_get('Version');
    strBlock = ReadText(TemplateFile);
    strBlock = strrep(strBlock, '@@BRAINSTORM_HOME@@', bst_get('BrainstormHomeDir'));
    strBlock = strrep(strBlock, '@@BRAINSTORM_VERSION@@', bstVersion.Version);
    strBlock = [blockStart, 10, strtrim(strBlock), 10, blockStop];
    % Update AGENTS.md
    AgentsFile = bst_fullfile(WorkDir, 'AGENTS.md');
    if ~file_exist(AgentsFile)
        WriteText(AgentsFile, [strBlock, 10, 10, '## My notes', 10, 10]);
    else
        strOld = ReadText(AgentsFile);
        iStart = strfind(strOld, blockStart);
        iStop  = strfind(strOld, blockStop);
        % If the markers were removed by the user: do not modify the file
        if (length(iStart) == 1) && (length(iStop) == 1) && (iStart < iStop)
            strNew = [strOld(1:iStart-1), strBlock, strOld(iStop + length(blockStop):end)];
            if ~isequal(strOld, strNew)
                WriteText(AgentsFile, strNew);
            end
        end
    end
    % Create CLAUDE.md
    ClaudeFile = bst_fullfile(WorkDir, 'CLAUDE.md');
    if ~file_exist(ClaudeFile)
        WriteText(ClaudeFile, ['@AGENTS.md', 10]);
    end
    % Copy the skills. Not critical: the assistant can start without them
    try
        bst_skills('Update', WorkDir);
    catch
        disp(['BST> Assistant: cannot update the skills: ' lasterr]); %#ok<LERR>
    end
end


%% ===== GET PROGRAMS =====
% All the programs supported, installed or not. Fields:
%  - Id       : Identifier, used in the preferences: 'claude', 'codex', 'codex_local', 'gemini', 'copilot'
%  - Exe      : Name of the executable
%  - Protocol : Messages exchanged with the chat (java/bst_chat.js): 'claude', 'codex', 'acp' (Agent Client Protocol)
%  - Label    : Name displayed in the interface
%  - Access   : What the user needs to use it (free or not)
%  - Url      : Installation instructions
% The arguments always ask for the approval of the user before running commands, even if the user configured another default mode
function sProgs = GetPrograms()
    sProgs = struct(...
        'Id',       {'claude', 'codex', 'codex_local', 'gemini', 'copilot'}, ...
        'Exe',      {'claude', 'codex', 'codex', 'gemini', 'copilot'}, ...
        'Protocol', {'claude', 'codex', 'codex', 'acp', 'acp'}, ...
        'Label',    {'Claude Code', 'Codex', 'Codex with a local model', 'Gemini CLI', 'GitHub Copilot CLI'}, ...
        'Access',   {'Claude subscription or API key (free with some university licenses)', ...
                     'ChatGPT plan or API key (free with some university licenses)', ...
                     'Free and private: the model runs on this computer with Ollama or LM Studio (needs a recent GPU or Apple Silicon)', ...
                     'Free with a Google account (daily limit)', ...
                     'Free for students and teachers (GitHub Education), limited free plan for everyone'}, ...
        'Url',      {'https://code.claude.com/docs', ...
                     'https://developers.openai.com/codex/cli', ...
                     'https://ollama.com', ...
                     'https://geminicli.com', ...
                     'https://docs.github.com/copilot/how-tos/copilot-cli'}, ...
        'Args',     {{'--permission-mode', 'default'}, ...
                     {'--sandbox', 'workspace-write', '--ask-for-approval', 'on-request'}, ...
                     {'--sandbox', 'workspace-write', '--ask-for-approval', 'on-request'}, ...
                     {'--approval-mode', 'default'}, ...
                     {}});
end


%% ===== FIND CLI =====
% Find the program to run: the one selected by the user (bst_get('AssistantCli')) if it is installed, or the first one installed
% OUTPUT: Structure {Id, Name, Protocol, Label, Path, Args, Env, Command, Local}, or [] if no program is installed
%         Name = Id: used to identify the program in all the functions
function Cli = FindCli(SearchDirs) %#ok<DEFNU>
    if (nargin < 1)
        sCli = FindAllCli();
    else
        sCli = FindAllCli(SearchDirs);
    end
    Cli = [];
    if isempty(sCli)
        return;
    end
    % Program selected by the user, if it is still installed
    iSel = find(strcmp({sCli.Name}, bst_get('AssistantCli')), 1);
    if isempty(iSel)
        iSel = 1;
    end
    Cli = sCli(iSel);
end

% Find all the programs installed: array of structures, or [] if none
function sCli = FindAllCli(SearchDirs) %#ok<DEFNU>
    sCli = [];
    isDefaultDirs = (nargin < 1);
    if isDefaultDirs
        SearchDirs = GetSearchDirs();
    end
    % Possible file extensions
    if ispc
        fileExt = {'.exe', '.cmd', '.bat'};
    else
        fileExt = {''};
    end
    sProgs = GetPrograms();
    LocalProvider = '';
    for iProg = 1:length(sProgs)
        progPath = FindProgram(sProgs(iProg).Exe, SearchDirs, fileExt);
        % Linux/MacOS: When Matlab is not started from a terminal, the path defined in the shell profile is not available
        if isempty(progPath) && isDefaultDirs && ~ispc
            [status, res] = system(['bash -lc "command -v ' sProgs(iProg).Exe '" 2>/dev/null']);
            res = strtrim(res);
            if (status == 0) && (exist(res, 'file') == 2)
                progPath = res;
            end
        end
        % VS Code installs a launcher "copilot" that only displays installation instructions: check that the program answers
        if ~isempty(progPath) && strcmp(sProgs(iProg).Id, 'copilot') && ~isempty(strfind(lower(file_win2unix(progPath)), 'copilot-shim'))
            [status, res] = system(['"' progPath '" --version']);
            if (status ~= 0) || ~isempty(strfind(lower(res), 'not found'))
                progPath = '';
            end
        end
        % Local model: Codex, and Ollama or LM Studio
        if ~isempty(progPath) && strcmp(sProgs(iProg).Id, 'codex_local')
            LocalProvider = FindLocalProvider(SearchDirs, fileExt);
            if isempty(LocalProvider)
                progPath = '';
            end
        end
        if ~isempty(progPath)
            Cli = struct();
            Cli.Id       = sProgs(iProg).Id;
            Cli.Name     = sProgs(iProg).Id;
            Cli.Protocol = sProgs(iProg).Protocol;
            Cli.Label    = sProgs(iProg).Label;
            Cli.Path     = progPath;
            Cli.Args     = sProgs(iProg).Args;
            Cli.Env      = cell(0,2);
            Cli.Local    = '';
            if strcmp(Cli.Id, 'codex_local')
                Cli.Local = LocalProvider;
                Cli.Args  = [Cli.Args, {'--oss', '--local-provider', LocalProvider}];
            end
            Cli.Command  = GetCommand(Cli);
            sCli = [sCli, Cli]; %#ok<AGROW>
        end
    end
end

% Program that runs the local models: 'ollama', 'lmstudio', or '' if none is installed
function LocalProvider = FindLocalProvider(SearchDirs, fileExt)
    LocalProvider = '';
    userDir = bst_get('UserDir');
    if ispc
        ollamaDirs = {bst_fullfile(getenv('LOCALAPPDATA'), 'Programs', 'Ollama')};
    elseif ismac
        ollamaDirs = {'/Applications/Ollama.app/Contents/Resources'};
    else
        ollamaDirs = {};
    end
    if ~isempty(FindProgram('ollama', [SearchDirs, ollamaDirs], fileExt))
        LocalProvider = 'ollama';
    elseif ~isempty(FindProgram('lms', [SearchDirs, {bst_fullfile(userDir, '.lmstudio', 'bin'), bst_fullfile(userDir, '.cache', 'lm-studio', 'bin')}], fileExt))
        LocalProvider = 'lmstudio';
    end
end

function progPath = FindProgram(progName, SearchDirs, fileExt)
    progPath = '';
    for iDir = 1:length(SearchDirs)
        for iExt = 1:length(fileExt)
            testFile = bst_fullfile(SearchDirs{iDir}, [progName, fileExt{iExt}]);
            if (exist(testFile, 'file') == 2)
                progPath = testFile;
                return;
            end
        end
    end
end

function SearchDirs = GetSearchDirs()
    SearchDirs = str_split(getenv('PATH'), pathsep);
    userDir = bst_get('UserDir');
    % The compiled version, started from a shortcut, may not receive the path of the user: add the common installation folders
    if ispc
        extraDirs = {bst_fullfile(userDir, '.local', 'bin'), bst_fullfile(getenv('APPDATA'), 'npm'), ...
                     bst_fullfile(getenv('LOCALAPPDATA'), 'Microsoft', 'WinGet', 'Links')};    % winget (example: Copilot CLI)
    else
        extraDirs = {bst_fullfile(userDir, '.local', 'bin'), '/opt/homebrew/bin', '/usr/local/bin', bst_fullfile(userDir, '.npm-global', 'bin')};
    end
    SearchDirs = [SearchDirs(:)', extraDirs];
    SearchDirs(cellfun(@isempty, SearchDirs)) = [];
end

function Command = GetCommand(Cli)
    Command = [{Cli.Path}, Cli.Args];
    % Windows scripts cannot be executed directly
    [tmp, tmp, ext] = bst_fileparts(Cli.Path);
    if ispc && ~strcmpi(ext, '.exe')
        Command = [{bst_fullfile(getenv('SystemRoot'), 'System32', 'cmd.exe'), '/c'}, Command];
    end
end


%% ===== SET VIEW =====
% Set the arguments of the program: to call before ConnectCli
%  - view      : 'chat'     = No terminal: the program exchanges JSON messages with java/bst_chat.js
%                'terminal' = Interactive interface of the program
%  - SessionId : Identifier of the conversation. For codex, new conversations do not have an identifier yet
%  - isResume  : If 1, continue an existing conversation
function Cli = SetView(Cli, view, SessionId, isResume) %#ok<DEFNU>
    isChat = strcmp(view, 'chat');
    switch (Cli.Name)
        case 'claude'
            if isChat
                Cli.Args = [{'-p', '--input-format', 'stream-json', '--output-format', 'stream-json', '--verbose', ...
                             '--include-partial-messages', '--permission-prompt-tool', 'stdio'}, Cli.Args];
            end
            if isResume
                Cli.Args = [Cli.Args, {'--resume', SessionId}];
            else
                Cli.Args = [Cli.Args, {'--session-id', SessionId}];
            end
        case {'codex', 'codex_local'}
            % In the chat: the sandbox, the approval policy, the provider and the conversation are set in the messages
            if isChat
                Cli.Args = {'app-server'};
            elseif isResume
                Cli = SetModel(Cli);
                Cli.Args = [Cli.Args, {'resume', SessionId}];
                Cli.Command = GetCommand(Cli);
                return;
            end
        case 'gemini'
            % The conversation is continued with the messages (session/load), only in the chat
            if isChat
                Cli.Args = [{'--acp'}, Cli.Args];
            end
            WriteGeminiSettings([]);
        case 'copilot'
            if isChat
                Cli.Args = [{'--acp', '--stdio'}, Cli.Args];
            end
    end
    Cli = SetModel(Cli);
end


%% ===== SET MODEL =====
% Add the model selected by the user (bst_get('AssistantModel')) to the command line
% Codex in the chat: the model is set in the messages (java/bst_chat.js)
function Cli = SetModel(Cli)
    model = GetModel(Cli.Name);
    isCodexChat = ismember(Cli.Name, {'codex', 'codex_local'}) && ~isempty(Cli.Args) && strcmp(Cli.Args{1}, 'app-server');
    if ~isempty(model) && ~isCodexChat
        Cli.Args = [Cli.Args, {'--model', model}];
    end
    % Effort and mode selected by the user (Codex in the chat: set in the messages)
    effort = GetEffort(Cli.Name);
    mode   = GetMode(Cli.Name);
    switch (Cli.Name)
        case 'claude'
            if ~isempty(effort)
                Cli.Args = [Cli.Args, {'--effort', effort}];
            end
            if ~isempty(mode)
                Cli.Args = SetArg(Cli.Args, '--permission-mode', mode);
            end
        case {'codex', 'codex_local'}
            if ~isCodexChat
                if ~isempty(effort)
                    Cli.Args = [Cli.Args, {'-c', ['model_reasoning_effort="' effort '"']}];
                end
                switch (mode)
                    case 'untrusted'
                        Cli.Args = SetArg(Cli.Args, '--ask-for-approval', 'untrusted');
                    case 'readonly'
                        Cli.Args = SetArg(SetArg(Cli.Args, '--sandbox', 'read-only'), '--ask-for-approval', 'never');
                end
            end
    end
    Cli.Command = GetCommand(Cli);
end

% Replace the value of an argument of the command line, or add it
function Args = SetArg(Args, name, value)
    iArg = find(strcmp(Args, name), 1);
    if ~isempty(iArg) && (iArg < length(Args))
        Args{iArg + 1} = value;
    else
        Args = [Args, {name, value}];
    end
end

% Default model of Codex for the local providers (option --oss)
function model = GetLocalDefaultModel(LocalProvider)
    if strcmp(LocalProvider, 'lmstudio')
        model = 'openai/gpt-oss-20b';
    else
        model = 'gpt-oss:20b';
    end
end

% Effort selected for a program, or '' for the default effort of the program
% Codex: the efforts of each model are listed by the program (java/bst_chat.js), only the format is checked here
function effort = GetEffort(CliName)
    sEffort = bst_get('AssistantEffort');
    effort = '';
    if isfield(sEffort, CliName)
        effort = sEffort.(CliName);
    end
    Efforts = GetEfforts(CliName);
    if isempty(Efforts) || (strcmp(CliName, 'claude') && ~ismember(effort, Efforts(:,1))) || isempty(regexp(effort, '^[a-z]+$', 'once'))
        effort = '';
    end
end

% Mode selected for a program, or '' for the default mode. Only the modes of GetModes are accepted
function mode = GetMode(CliName)
    sMode = bst_get('AssistantMode');
    mode = '';
    if isfield(sMode, CliName)
        mode = sMode.(CliName);
    end
    Modes = GetModes(CliName);
    if isempty(Modes) || ~ismember(mode, Modes(:,1))
        mode = '';
    end
end


%% ===== GET EFFORTS =====
% Efforts proposed in the menu of the chat: {name, label; ...}. Name '' = default effort of the program. Empty: no menu
% Codex: the efforts available for each model are added by the chat (java/bst_chat.js)
function Efforts = GetEfforts(CliName)
    switch (CliName)
        case 'claude'
            Efforts = {'',       'Default effort'; ...
                       'low',    'Low'; ...
                       'medium', 'Medium'; ...
                       'high',   'High'; ...
                       'xhigh',  'Extra high'; ...
                       'max',    'Maximum'};
        case 'codex'
            Efforts = {'', 'Default effort'};
        otherwise
            Efforts = cell(0,2);
    end
end


%% ===== GET MODES =====
% Modes proposed in the menu of the chat: {name, label, short label, description; ...}. Name '' = default mode. Empty: no menu
% There is no mode without any approval: the user always decides what the assistant can change
function Modes = GetModes(CliName)
    switch (CliName)
        case 'claude'
            Modes = {'',            'Ask before changes', 'Ask first',  'Asks for your approval before changing a file or running a command'; ...
                     'acceptEdits', 'Accept file edits',  'Auto-edit',  'Changes files of the workspace folder without asking. Still asks before running commands'; ...
                     'plan',        'Plan only',          'Plan only',  'Explains what it would do, without changing anything. You approve the plan to start'};
        case {'codex', 'codex_local'}
            Modes = {'',          'Work in the workspace folder', 'Workspace', 'Changes files and runs commands in the workspace folder without asking. Asks before going outside'; ...
                     'untrusted', 'Ask before changes',           'Ask first', 'Asks for your approval before changing a file or running a command that is not read-only'; ...
                     'readonly',  'Read only',                    'Read only', 'Reads files and answers, without changing anything'};
        otherwise
            Modes = cell(0,4);
    end
end


% Model selected for a program, or '' for the default model of the program
function model = GetModel(CliName)
    sModel = bst_get('AssistantModel');
    model = '';
    if isfield(sModel, CliName)
        model = sModel.(CliName);
    end
end


%% ===== GET MODELS =====
% Models proposed in the menu of the chat: {name, label; ...}. Name '' = default model of the program
% Claude Code and Gemini CLI: aliases, always pointing at the latest version of each model
% Codex, Copilot: the list is requested from the program when the chat starts (java/bst_chat.js), this is only the first entry
% Codex with a local model: models downloaded in Ollama or LM Studio, or the most common ones if the program is not running
function Models = GetModels(CliName, LocalProvider) %#ok<DEFNU>
    switch (CliName)
        case 'codex_local'
            if (nargin < 2) || isempty(LocalProvider)
                LocalProvider = 'ollama';
            end
            Models = {'', ['Default model (' GetLocalDefaultModel(LocalProvider) ')']};
            names = {};
            try
                opt = weboptions('Timeout', 2);
                if strcmp(LocalProvider, 'ollama')
                    res = webread('http://localhost:11434/api/tags', opt);
                    names = arrayfun(@(m)m.name, res.models(:)', 'UniformOutput', 0);
                else
                    res = webread('http://localhost:1234/v1/models', opt);
                    names = arrayfun(@(m)m.id, res.data(:)', 'UniformOutput', 0);
                end
            catch
                % Not running: models proposed by Codex
                if strcmp(LocalProvider, 'ollama')
                    names = {'gpt-oss:20b', 'gpt-oss:120b'};
                else
                    names = {'openai/gpt-oss-20b', 'openai/gpt-oss-120b'};
                end
            end
            for i = 1:length(names)
                Models(end+1,:) = {names{i}, names{i}}; %#ok<AGROW>
            end
        case 'claude'
            Models = {'',       'Default model'; ...
                      'opus',   'Opus'; ...
                      'sonnet', 'Sonnet'; ...
                      'haiku',  'Haiku'};
        case 'gemini'
            Models = {'',           'Default model (automatic)'; ...
                      'pro',        'Pro'; ...
                      'flash',      'Flash'; ...
                      'flash-lite', 'Flash-Lite'};
        otherwise
            Models = {'', 'Default model'};
    end
end


%% ===== FIND SESSION =====
% Find the file where the program saved the conversation, to continue it in another view
% Gemini CLI, Copilot CLI: not supported, the conversation is continued only in the chat (java/bst_chat.js)
% INPUTS:
%    - SessionId : Identifier of the conversation, or '' if it is not known
%    - minTime   : If not empty, the user may have opened another conversation in the terminal: get the last one modified after this time
% OUTPUT: Structure {Id, File}, or [] if nothing was saved
function sSession = FindSession(CliName, SessionId, minTime) %#ok<DEFNU>
    sSession = [];
    files = [];
    switch (CliName)
        case 'claude'
            % <config>/projects/<folder>/<SessionId>.jsonl
            ProjDir = bst_fullfile(GetConfigDir('CLAUDE_CONFIG_DIR', '.claude'), 'projects', regexprep(bst_get('UserAssistantDir'), '[^a-zA-Z0-9]', '-'));
            files = dir(bst_fullfile(ProjDir, '*.jsonl'));
            dirs  = repmat({ProjDir}, 1, length(files));
        case {'codex', 'codex_local'}
            % <config>/sessions/<year>/<month>/<day>/rollout-<date>-<SessionId>.jsonl: look in the folders of the last days
            dirs = {};
            DayDirs = cell(1,0);
            for iDay = 0:7
                DayDirs{end+1} = bst_fullfile(GetConfigDir('CODEX_HOME', '.codex'), 'sessions', datestr(now - iDay, 'yyyy'), datestr(now - iDay, 'mm'), datestr(now - iDay, 'dd')); %#ok<AGROW>
                dayFiles = dir(bst_fullfile(DayDirs{end}, 'rollout-*.jsonl'));
                files = [files; dayFiles(:)]; %#ok<AGROW>
                dirs  = [dirs, repmat(DayDirs(end), 1, length(dayFiles))]; %#ok<AGROW>
            end
    end
    if isempty(files)
        return;
    end
    fileIds = regexp({files.name}, '[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}(?=\.jsonl$)', 'match', 'once');
    iFile = find(strcmp(fileIds, SessionId) & ~cellfun(@isempty, fileIds), 1);
    if ~isempty(minTime)
        % From the most recent to the oldest (the precision of the dates is one second)
        [tmp, iSort] = sort([files.datenum], 'descend');
        iSort([files(iSort).datenum] < minTime - 2/86400) = [];
        for i = iSort
            if ~isempty(fileIds{i}) && (strcmp(CliName, 'claude') || IsCodexWorkspace(bst_fullfile(dirs{i}, files(i).name)))
                iFile = i;
                break;
            end
        end
    end
    if ~isempty(iFile)
        sSession = struct('Id', fileIds{iFile}, 'File', bst_fullfile(dirs{iFile}, files(iFile).name));
    end
end

% Check that a codex conversation was started by the user in the workspace of the assistant: first line of the file
function isOk = IsCodexWorkspace(FileName)
    isOk = 0;
    fid = fopen(FileName, 'r', 'n', 'UTF-8');
    if (fid < 0)
        return;
    end
    strLine = fgetl(fid);
    fclose(fid);
    try
        sMeta = jsondecode(strLine);
        isOk = strcmpi(file_win2unix(sMeta.payload.cwd), file_win2unix(bst_get('UserAssistantDir'))) && ischar(sMeta.payload.source);
    catch
        % Unknown format: ignore this file
    end
end

function ConfigDir = GetConfigDir(envName, defDir)
    ConfigDir = getenv(envName);
    if isempty(ConfigDir)
        ConfigDir = bst_fullfile(bst_get('UserDir'), defDir);
    end
end


%% ===== SIGN IN =====
function errMsg = SignIn(Cli, WorkDir) %#ok<DEFNU>
    switch (Cli.Name)
        case 'claude',       Cli.Args = {'auth', 'login'};
        case 'codex',        Cli.Args = {'login'};
        case 'codex_local'   % No account: Ollama or LM Studio must be running
        case 'gemini',       Cli.Args = {};        % Proposes to sign in when it starts
        case 'copilot',      Cli.Args = {};        % Sign in with the command /login
    end
    Cli.Command = GetCommand(Cli);
    errMsg = OpenSystemTerminal(Cli, WorkDir);
end


%% ===== GET CONNECT MODES =====
% List of the options to let the assistant execute code in the current session (the default is none of them)
function sModes = GetConnectModes()
    % Brainstorm
    sModes(1).Mode    = 'brainstorm';
    sModes(1).Label   = 'Brainstorm server (built-in)';
    sModes(1).Tooltip = ['<HTML><B>Brainstorm server</B>: included in Brainstorm, nothing to install.<BR>' ...
                         'Works with all the versions of Matlab (>= 2016b), and is designed for the compiled version.<BR>' ...
                         'If Brainstorm is busy, the assistant is informed immediately and nothing is executed.<BR>' ...
                         'Disconnecting has an immediate effect.'];
    sModes(1).Error   = '';
    if (exist('jsondecode', 'builtin') ~= 5)
        sModes(1).Error = 'Requires Matlab 2016b or newer.';
    end
    % MathWorks
    sModes(2).Mode    = 'matlab';
    sModes(2).Label   = 'Matlab MCP Server (MathWorks)';
    sModes(2).Tooltip = ['<HTML><B>Matlab MCP Server</B>: official server from MathWorks, to install separately (see Help).<BR>' ...
                         'Requires Matlab >= 2023a, not available in the compiled version.<BR>' ...
                         'Additional tools: code analysis, execution of files and unit tests, list of toolboxes.<BR>' ...
                         'If Matlab is busy, the assistant waits. Matlab remains shared until you close it.'];
    sModes(2).Error   = '';
    if bst_iscompiled()
        sModes(2).Error = 'Not available in the compiled version of Brainstorm.';
    elseif (bst_get('MatlabVersion') < 914)
        sModes(2).Error = 'Requires Matlab 2023a or newer.';
    end
end


%% ===== CONNECT =====
function [sConnect, errMsg] = Connect(mode) %#ok<DEFNU>
    sConnect = [];
    errMsg = '';
    Disconnect();
    % Check if this option is available
    sModes = GetConnectModes();
    sMode = sModes(strcmp({sModes.Mode}, mode));
    if isempty(sMode)
        errMsg = ['Invalid mode: ' mode];
    else
        errMsg = sMode.Error;
    end
    if ~isempty(errMsg)
        return;
    end
    sNew = struct('Mode', mode, 'Label', sMode.Label, 'Url', '', 'Key', '', 'Program', '');
    switch (mode)
        case 'brainstorm'
            [sServer, errMsg] = bst_mcp('Start');
            if ~isempty(errMsg)
                return;
            end
            sNew.Url = sServer.Url;
            sNew.Key = sServer.Key;
        case 'matlab'
            % Find program
            sNew.Program = FindMatlabMcp();
            if isempty(sNew.Program)
                errMsg = 'The program "matlab-mcp-server" was not found.';
                return;
            end
            % Share the current session: Matlab add-on installed by the server
            if ~exist('shareMATLABSession', 'file')
                errMsg = ['The Matlab add-on "MATLAB MCP Server Toolbox" is not installed.' 10 10 ...
                          'Run this command in a system terminal, then restart Matlab:' 10 ...
                          '"' sNew.Program '" --setup-matlab "--matlab-root=' matlabroot '"'];
                return;
            end
            try
                feval('shareMATLABSession');
            catch
                errMsg = ['Could not share the Matlab session:' 10 lasterr];
                return;
            end
    end
    sConnect = sNew;
    setappdata(0, 'BstAssistantConnect', sConnect);
end


%% ===== DISCONNECT =====
% Note: There is no function to stop sharing a session with the Matlab MCP Server
function Disconnect()
    bst_mcp('Stop');
    if isappdata(0, 'BstAssistantConnect')
        rmappdata(0, 'BstAssistantConnect');
    end
end


%% ===== GET CONNECTION =====
function sConnect = GetConnection() %#ok<DEFNU>
    sConnect = getappdata(0, 'BstAssistantConnect');
    if ~isempty(sConnect) && strcmp(sConnect.Mode, 'brainstorm') && isempty(bst_mcp('GetServer'))
        sConnect = [];
    end
end


%% ===== FIND MATLAB MCP SERVER =====
function progPath = FindMatlabMcp()
    % Selected previously by the user
    progPath = bst_get('MatlabMcpExe');
    if ~isempty(progPath)
        return;
    end
    if ispc
        progNames = {'matlab-mcp-server.exe', 'matlab-mcp-server-windows-x64.exe'};
    elseif ismac
        progNames = {'matlab-mcp-server', 'matlab-mcp-server-macos-arm64', 'matlab-mcp-server-macos-x64'};
    else
        progNames = {'matlab-mcp-server', 'matlab-mcp-server-linux-x64'};
    end
    SearchDirs = [GetSearchDirs(), {bst_fullfile(bst_get('UserDir'), 'Downloads')}];
    for iProg = 1:length(progNames)
        progPath = FindProgram(progNames{iProg}, SearchDirs, {''});
        if ~isempty(progPath)
            return;
        end
    end
end


%% ===== CONNECT CLI =====
% The connection is passed only with the command line and the environment variables of the program:
% the configuration files of the user are not modified
function Cli = ConnectCli(Cli, sConnect) %#ok<DEFNU>
    % The address and the key of the Brainstorm server change every time it is started
    if strcmp(sConnect.Mode, 'brainstorm')
        Cli.Env = {'BRAINSTORM_MCP_URL', sConnect.Url; ...
                   'BRAINSTORM_MCP_KEY', sConnect.Key};
    end
    % Connect only to this Matlab session, never start another one
    matlabArgs = {'--matlab-session-mode=existing', '--disable-telemetry=true'};
    switch (Cli.Name)
        case 'claude'
            switch (sConnect.Mode)
                case 'brainstorm'
                    sServers.brainstorm = struct('type', 'http', 'url', '${BRAINSTORM_MCP_URL}', ...
                        'headers', struct('Authorization', 'Bearer ${BRAINSTORM_MCP_KEY}'), 'timeout', 3600000);
                case 'matlab'
                    sServers.matlab = struct('type', 'stdio', 'command', sConnect.Program, 'args', {matlabArgs}, 'timeout', 3600000);
            end
            ConfigFile = bst_fullfile(bst_get('BrainstormUserDir'), 'assistant_mcp.json');
            WriteText(ConfigFile, jsonencode(struct('mcpServers', sServers)));
            mcpArgs = {'--mcp-config', ConfigFile};
        case {'codex', 'codex_local'}
            switch (sConnect.Mode)
                case 'brainstorm'
                    mcpArgs = {'-c', ['mcp_servers.brainstorm.url=' sConnect.Url], ...
                               '-c', 'mcp_servers.brainstorm.bearer_token_env_var=BRAINSTORM_MCP_KEY', ...
                               '-c', 'mcp_servers.brainstorm.tool_timeout_sec=3600'};
                case 'matlab'
                    mcpArgs = {'-c', ['mcp_servers.matlab.command=' sConnect.Program], ...
                               '-c', ['mcp_servers.matlab.args=[''' matlabArgs{1} ''',''' matlabArgs{2} ''']'], ...
                               '-c', 'mcp_servers.matlab.env_vars=[''WINDIR'',''DISPLAY'']', ...
                               '-c', 'mcp_servers.matlab.tool_timeout_sec=3600'};
            end
        case 'gemini'
            % Chat: the servers are sent with the messages (GetAcpServers)
            % Terminal: settings of the workspace, read when the program starts. The key is read from the environment
            mcpArgs = {};
            if ~any(strcmp(Cli.Args, '--acp'))
                switch (sConnect.Mode)
                    case 'brainstorm'
                        sServers.brainstorm = struct('httpUrl', sConnect.Url, 'headers', struct('Authorization', 'Bearer $BRAINSTORM_MCP_KEY'), 'timeout', 3600000);
                    case 'matlab'
                        sServers.matlab = struct('command', sConnect.Program, 'args', {matlabArgs}, 'timeout', 3600000);
                end
                WriteGeminiSettings(sServers);
            end
        case 'copilot'
            % Chat: the servers are sent with the messages (GetAcpServers)
            % Terminal: configuration file added to the configuration of the user
            mcpArgs = {};
            if ~any(strcmp(Cli.Args, '--acp'))
                switch (sConnect.Mode)
                    case 'brainstorm'
                        % The key changes every time the server starts. File readable only by the user (Linux/MacOS)
                        sServers.brainstorm = struct('type', 'http', 'url', sConnect.Url, 'headers', struct('Authorization', ['Bearer ' sConnect.Key]), 'tools', {{'*'}});
                    case 'matlab'
                        sServers.matlab = struct('type', 'local', 'command', sConnect.Program, 'args', {matlabArgs}, 'tools', {{'*'}});
                end
                ConfigFile = bst_fullfile(bst_get('BrainstormUserDir'), 'assistant_mcp_copilot.json');
                WriteText(ConfigFile, '');
                if ~ispc
                    system(['chmod 600 ' QuoteShell(ConfigFile)]);
                end
                WriteText(ConfigFile, jsonencode(struct('mcpServers', sServers)));
                mcpArgs = {'--additional-mcp-config', ['@' ConfigFile]};
            end
    end
    Cli.Args    = [mcpArgs, Cli.Args];
    Cli.Command = GetCommand(Cli);
end


%% ===== GET ACP SERVERS =====
% Servers sent by the chat to the programs that use the Agent Client Protocol (session/new): Gemini CLI, Copilot CLI
% OUTPUT: Cell array of structures, encoded as a JSON array. Empty if not connected
function Servers = GetAcpServers(sConnect) %#ok<DEFNU>
    Servers = {};
    if isempty(sConnect)
        return;
    end
    switch (sConnect.Mode)
        case 'brainstorm'
            Servers{1} = struct('type', 'http', 'name', 'brainstorm', 'url', sConnect.Url, ...
                'headers', {{struct('name', 'Authorization', 'value', ['Bearer ' sConnect.Key])}});
        case 'matlab'
            Servers{1} = struct('name', 'matlab', 'command', sConnect.Program, ...
                'args', {{'--matlab-session-mode=existing', '--disable-telemetry=true'}}, 'env', {{}});
    end
end


%% ===== GEMINI SETTINGS =====
% Settings of Gemini CLI in the workspace (<workspace>/.gemini/settings.json): instructions in AGENTS.md, and servers if connected
% Rewritten every time the program starts: the settings of the user (~/.gemini) are not modified
function WriteGeminiSettings(sServers)
    sSettings.context.fileName = {'AGENTS.md'};
    if ~isempty(sServers)
        sSettings.mcpServers = sServers;
    end
    SettingsDir = bst_fullfile(bst_get('UserAssistantDir'), '.gemini');
    if ~isdir(SettingsDir)
        mkdir(SettingsDir);
    end
    WriteText(bst_fullfile(SettingsDir, 'settings.json'), jsonencode(sSettings));
end


%% ===== TERMINAL LIBRARIES =====
% These libraries are not distributed with Brainstorm: they are downloaded from their official repositories, after confirmation.
% All these versions are compatible with Java 8. See the documentation: doc/assistant/embedded_terminal.md. Columns: {Download URL, SHA-256}
function Libs = GetTerminalLibs()
    urlJet   = 'https://packages.jetbrains.team/maven/p/ij/intellij-dependencies/org/jetbrains/';
    urlMaven = 'https://repo1.maven.org/maven2/';
    Libs = {...
        [urlJet,   'jediterm/jediterm-pty/2.45/jediterm-pty-2.45.jar'],              'b9a64333af08428d4a011887dc5899b330aa233c77cf1ff745740fce006a9da9'; ...
        [urlMaven, 'org/jetbrains/pty4j/pty4j/0.12.10-jdk8/pty4j-0.12.10-jdk8.jar'], 'c511dbee25a4be4fcc1342461db26b23a31d94b800c758e06a517aeb27e0650b'; ...
        [urlJet,   'pty4j/purejavacomm/0.0.11.1/purejavacomm-0.0.11.1.jar'],         '31c048a86057e07272429aa26e90713edbde96af9747362f27470d8e86a398a3'; ...
        [urlMaven, 'net/java/dev/jna/jna/5.12.1/jna-5.12.1.jar'],                    '91a814ac4f40d60dee91d842e1a8ad874c62197984403d0e3c30d39e55cf53b3'; ...
        [urlMaven, 'net/java/dev/jna/jna-platform/5.12.1/jna-platform-5.12.1.jar'],  '8ce969116cac95bd61b07a8d5e07174b352e63301473caac72c395e3c08488d2'; ...
        [urlMaven, 'org/jetbrains/annotations/20.1.0/annotations-20.1.0.jar'],       'edc8e3ec9796a5f41c1ae44b2d318507ee6ac1212f121d93d33699b3d0aff638'; ...
        [urlMaven, 'com/google/guava/guava/25.1-jre/guava-25.1-jre.jar'],            '6db0c3a244c397429c2e362ea2837c3622d5b68bb95105d37c21c36e5bc70abf'; ...
        [urlMaven, 'ch/qos/reload4j/reload4j/1.2.25/reload4j-1.2.25.jar'],           'e71115175c4b080cf51dd72097165ea001ff9fafdc4f79d88049d0b1ecca979c'; ...
        [urlMaven, 'org/slf4j/slf4j-api/1.7.36/slf4j-api-1.7.36.jar'],               'd3ef575e3e4979678dc01bf1dcce51021493b4d11fb7f1be8ad982877c16a1c0'; ...
        [urlMaven, 'org/slf4j/slf4j-nop/1.7.36/slf4j-nop-1.7.36.jar'],               'c214958b07816cb4412b30c7bdbd4308ffdc6ba2a83767b8f3a9229cbd9274d6'};
end

% List of local files, and which ones are missing
function [LibFiles, isMissing, LibDir] = GetTerminalFiles()
    LibDir = bst_fullfile(bst_get('BrainstormUserDir'), 'assistant_terminal');
    Libs = GetTerminalLibs();
    LibFiles  = cell(1, size(Libs,1));
    isMissing = false(1, size(Libs,1));
    for i = 1:size(Libs,1)
        iSlash = find(Libs{i,1} == '/', 1, 'last');
        LibFiles{i}  = bst_fullfile(LibDir, Libs{i,1}(iSlash+1:end));
        isMissing(i) = ~file_exist(LibFiles{i});
    end
end


%% ===== IS TERMINAL SUPPORTED =====
function [isOk, msg] = IsTerminalSupported()
    isOk = 1;
    msg = '';
    % The script engine Nashorn was removed from Java 15
    try
        javaObject('jdk.nashorn.api.scripting.NashornScriptEngineFactory');
    catch
        isOk = 0;
        msg = ['The chat and the embedded terminal require the version of Java included in Matlab (Java 8).' 10 ...
               'Current version: ' version('-java')];
    end
end


%% ===== INSTALL TERMINAL =====
function [isOk, msg] = InstallTerminal(isInteractive) %#ok<DEFNU>
    % Parse inputs
    if (nargin < 1) || isempty(isInteractive)
        isInteractive = 1;
    end
    isOk = 1;
    msg = '';
    % Nothing to download
    [LibFiles, isMissing, LibDir] = GetTerminalFiles();
    if ~any(isMissing)
        return;
    end
    % Ask for confirmation
    if isInteractive
        isOk = java_dialog('confirm', [...
            'The embedded terminal requires third-party Java libraries (8 Mb):' 10 ...
            ' - JediTerm (license LGPLv3 or Apache 2.0) and pty4j (license EPL 1.0), by JetBrains' 10 ...
            ' - JNA, PureJavaComm, Guava, reload4j, SLF4J, JetBrains annotations' 10 10 ...
            'They are not part of Brainstorm, and will be downloaded from:' 10 ...
            'packages.jetbrains.team and repo1.maven.org' 10 10 ...
            'Download them now?' 10 ...
            '(otherwise, the assistant opens in a system terminal)' 10 10], 'Assistant');
        if ~isOk
            msg = 'Download of the embedded terminal cancelled.';
            return;
        end
    end
    % Create folder
    if ~isdir(LibDir) && ~mkdir(LibDir)
        isOk = 0;
        msg = ['Cannot create folder: ' LibDir];
        return;
    end
    % Download missing files
    Libs = GetTerminalLibs();
    isProgress = bst_progress('isVisible');
    if ~isProgress
        bst_progress('start', 'Assistant', 'Downloading terminal libraries...', 0, nnz(isMissing));
    end
    for i = find(isMissing)
        msg = DownloadLib(Libs{i,1}, Libs{i,2}, LibFiles{i});
        if ~isempty(msg)
            isOk = 0;
            msg = ['Could not download: ' Libs{i,1} 10 msg];
            break;
        end
        if ~isProgress
            bst_progress('inc', 1);
        end
    end
    if ~isProgress
        bst_progress('stop');
    end
end

% Download to a temporary file, so that the final file exists only if it is valid
function errMsg = DownloadLib(url, sha, LibFile)
    tmpFile = [LibFile, '.tmp'];
    errMsg = bst_websave(tmpFile, url);
    if isempty(errMsg) && ~file_exist(tmpFile)
        errMsg = 'File was not saved.';
    elseif isempty(errMsg) && ~strcmpi(GetSha256(tmpFile), sha)
        errMsg = 'This is not the expected file (invalid SHA-256).';
    end
    if isempty(errMsg) && ~movefile(tmpFile, LibFile)
        errMsg = ['Cannot write file: ' LibFile];
    end
    if ~isempty(errMsg) && file_exist(tmpFile)
        delete(tmpFile);
    end
end


%% ===== CREATE ENGINE =====
% Create a script engine, for controlling one chat or one terminal
function [jEngine, msg] = CreateEngine(view) %#ok<DEFNU>
    jEngine = [];
    [isOk, msg] = IsTerminalSupported();
    if ~isOk
        return;
    end
    % The parent is the class loader of the Java extensions: the old libraries included in Matlab are not visible
    jSystemLoader = java.lang.ClassLoader.getSystemClassLoader();
    jLoader = jSystemLoader.getParent();
    % The chat uses only the standard Java libraries
    if strcmp(view, 'terminal')
        [LibFiles, isMissing] = GetTerminalFiles();
        if any(isMissing)
            msg = 'The libraries of the embedded terminal are not installed.';
            return;
        end
    end
    try
        if strcmp(view, 'terminal')
            % Keep the same class loader during all the Matlab session: the native libraries are loaded only once
            jTermLoader = getappdata(0, 'BstAssistantLoader');
            if isempty(jTermLoader)
                jUrls = javaArray('java.net.URL', length(LibFiles));
                for i = 1:length(LibFiles)
                    jFile = java.io.File(LibFiles{i});
                    jUrls(i) = jFile.toURI().toURL();
                end
                jTermLoader = java.net.URLClassLoader(jUrls, jLoader);
                setappdata(0, 'BstAssistantLoader', jTermLoader);
            end
            jLoader = jTermLoader;
        end
        jFactory = javaObject('jdk.nashorn.api.scripting.NashornScriptEngineFactory');
        jEngine = jFactory.getScriptEngine(jLoader);
        jEngine.eval(ReadText(bst_fullfile(bst_get('BrainstormHomeDir'), 'java', ['bst_' view '.js'])));
    catch
        jEngine = [];
        msg = ['Could not load the ' view ': ' 10 lasterr];
    end
end


%% ===== OPEN SYSTEM TERMINAL =====
% Run the program in a terminal window of the operating system, which is not controlled by Brainstorm
function errMsg = OpenSystemTerminal(Cli, WorkDir) %#ok<DEFNU>
    errMsg = '';
    if ispc
        % The environment of Matlab is transmitted to the program
        for i = 1:size(Cli.Env, 1)
            setenv(Cli.Env{i,1}, Cli.Env{i,2});
        end
        status = system(['start "Brainstorm assistant" /D "' WorkDir '" cmd.exe /k ""' Cli.Path '"' sprintf(' "%s"', Cli.Args{:}) '"']);
        for i = 1:size(Cli.Env, 1)
            setenv(Cli.Env{i,1}, '');
        end
    else
        % Write a startup script
        ScriptFile = bst_fullfile(bst_get('BrainstormUserDir'), 'assistant_start.command');
        quotedCmd = cellfun(@QuoteShell, Cli.Command, 'UniformOutput', 0);
        strEnv = '';
        for i = 1:size(Cli.Env, 1)
            strEnv = [strEnv, 'export ' Cli.Env{i,1} '=' QuoteShell(Cli.Env{i,2}) 10]; %#ok<AGROW>
        end
        % This script may contain the key of the server: readable only by the user
        WriteText(ScriptFile, '');
        system(['chmod 700 ' QuoteShell(ScriptFile)]);
        WriteText(ScriptFile, ['#!/bin/bash' 10 strEnv ...
            'export PATH=' QuoteShell(bst_fileparts(Cli.Path)) ':"$PATH"' 10 ...
            'cd ' QuoteShell(WorkDir) ' || exit 1' 10 ...
            'exec' sprintf(' %s', quotedCmd{:}) 10]);
        qScript = QuoteShell(ScriptFile);
        if ismac
            status = system(['open -a Terminal ' qScript]);
        else
            % Start the first terminal available, without the libraries of Matlab
            status = system(['unset LD_LIBRARY_PATH; ' ...
                'if command -v gnome-terminal >/dev/null; then gnome-terminal -- ' qScript ' & exit 0; fi; ' ...
                'for t in x-terminal-emulator konsole xfce4-terminal xterm; do ' ...
                'if command -v $t >/dev/null; then $t -e ' qScript ' & exit 0; fi; done; exit 1']);
        end
    end
    if (status ~= 0)
        errMsg = ['Could not open a system terminal.' 10 'Open it manually, and run "' Cli.Name '" from folder: ' 10 WorkDir];
    end
end

function str = QuoteShell(str)
    str = ['''', strrep(str, '''', '''\'''''), ''''];
end


%% ===== FILE FUNCTIONS =====
function str = ReadText(FileName)
    fid = fopen(FileName, 'r', 'n', 'UTF-8');
    if (fid < 0)
        error(['Cannot open file: ' FileName]);
    end
    str = fread(fid, [1, Inf], '*char');
    fclose(fid);
    str = strrep(str, char([13 10]), char(10));
end

function WriteText(FileName, str)
    fid = fopen(FileName, 'w', 'n', 'UTF-8');
    if (fid < 0)
        error(['Cannot write file: ' FileName]);
    end
    fwrite(fid, str, 'char');
    fclose(fid);
end

function hash = GetSha256(FileName)
    fid = fopen(FileName, 'r');
    data = fread(fid, Inf, '*uint8');
    fclose(fid);
    jDigest = java.security.MessageDigest.getInstance('SHA-256');
    jDigest.update(data);
    hash = sprintf('%02x', typecast(jDigest.digest(), 'uint8'));
end
