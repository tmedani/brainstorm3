function varargout = bst_skills(varargin)
% BST_SKILLS: Skills of the AI assistant: guides that the assistant opens only when it needs them.
%
% USAGE:            bst_skills('Update', WorkDir)      % Copy the skills to the workspace, where the programs read them
%        sSkills = bst_skills('List', WorkDir)        % Skills available: array of structures (name, description, dir, isBrainstorm)
%         errMsg = bst_skills('Install', SkillDir, WorkDir) % Add the skill of a folder to the skills of the user, without asking
%                  bst_skills('Add')                   % Ask for a folder, show its contents, and add it if the user agrees
%                  bst_skills('AddMenu', jMenu)        % Create the menu "Skills" of the Assistant tab
%                  bst_skills('Help')                  % Display the section "Skills" of the user guide
%        errList = bst_skills('Check')                 % For the developers: find the functions, processes and options named in the skills that do not exist
%
% A skill is a folder with a text file SKILL.md: a header (name, description), then the instructions. It can contain other files.
%    - Skills of Brainstorm : <brainstorm3>/doc/assistant/skills/<name>/
%    - Skills of the user   : <workspace>/skills/<name>/
% Both are copied to <workspace>/.claude/skills/ (Claude Code) and <workspace>/.agents/skills/ (Codex, Gemini CLI, Copilot CLI).
% The copied folders contain a file MARKER: only these folders are updated or deleted, the other ones are never modified.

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


%% ===== UPDATE =====
% Called every time the assistant starts (see bst_assistant>GetWorkspace)
function Update(WorkDir) %#ok<DEFNU>
    MARKER = 'copied_by_brainstorm.txt';
    UserDir = bst_fullfile(WorkDir, 'skills');
    if ~isdir(UserDir)
        mkdir(UserDir);
    end
    % Skills of Brainstorm, then skills of the user. Same name: the one from Brainstorm is used
    SrcDirs = [ListDirs(bst_fullfile(bst_get('BrainstormDocDir'), 'assistant', 'skills')), ListDirs(UserDir)];
    [tmp, iFirst] = unique(cellfun(@GetDirName, SrcDirs, 'UniformOutput', 0), 'first'); %#ok<ASGLU>
    SrcDirs = SrcDirs(sort(iFirst));
    for agent = {'.claude', '.agents'}
        DestRoot = bst_fullfile(WorkDir, agent{1}, 'skills');
        if ~isdir(DestRoot)
            mkdir(DestRoot);
        end
        % Delete the copies of the skills that do not exist anymore
        OldDirs = ListDirs(DestRoot);
        for i = 1:length(OldDirs)
            if file_exist(bst_fullfile(OldDirs{i}, MARKER)) && ~any(strcmp(GetDirName(OldDirs{i}), cellfun(@GetDirName, SrcDirs, 'UniformOutput', 0)))
                rmdir(OldDirs{i}, 's');
            end
        end
        % Copy the new skills, and the ones that changed
        for i = 1:length(SrcDirs)
            DestDir = bst_fullfile(DestRoot, GetDirName(SrcDirs{i}));
            if isdir(DestDir)
                % Folder added by the user: do not modify
                if ~file_exist(bst_fullfile(DestDir, MARKER)) || IsSameDir(SrcDirs{i}, DestDir, MARKER)
                    continue;
                end
                rmdir(DestDir, 's');
            end
            copyfile(SrcDirs{i}, DestDir, 'f');
            fid = fopen(bst_fullfile(DestDir, MARKER), 'w');
            fprintf(fid, 'Copied from: %s\nDo not edit the files in this folder: they are replaced when the assistant starts.\n', SrcDirs{i});
            fclose(fid);
        end
    end
end


%% ===== LIST =====
% Skills copied to the workspace by Update(), and folders added there by the user
function sSkills = List(WorkDir)
    sSkills = repmat(struct('name', '', 'description', '', 'dir', '', 'isBrainstorm', 0), 1, 0);
    BstNames = cellfun(@GetDirName, ListDirs(bst_fullfile(bst_get('BrainstormDocDir'), 'assistant', 'skills')), 'UniformOutput', 0);
    Dirs = ListDirs(bst_fullfile(WorkDir, '.claude', 'skills'));
    for i = 1:length(Dirs)
        [tmp, description] = ReadHeader(Dirs{i}); %#ok<ASGLU>
        sSkills(i).name         = GetDirName(Dirs{i});
        sSkills(i).description  = description;
        sSkills(i).dir          = Dirs{i};
        sSkills(i).isBrainstorm = ismember(sSkills(i).name, BstNames);
    end
end


%% ===== INSTALL =====
% The folder is copied to <workspace>/skills/. An existing skill with the same name is not replaced
function errMsg = Install(SkillDir, WorkDir)
    errMsg = CheckSkill(SkillDir, WorkDir);
    if isempty(errMsg)
        [isOk, msg] = copyfile(SkillDir, bst_fullfile(WorkDir, 'skills', GetDirName(SkillDir)), 'f');
        if isOk
            Update(WorkDir);
        else
            errMsg = ['Cannot copy the skill: ' msg];
        end
    end
end

function errMsg = CheckSkill(SkillDir, WorkDir)
    errMsg = '';
    SkillName = GetDirName(SkillDir);
    if ~file_exist(bst_fullfile(SkillDir, 'SKILL.md'))
        errMsg = ['This folder is not a skill: it does not contain a file SKILL.md.' 10 'If it contains several skills, select the folder of one of them.'];
        return;
    end
    [name, description] = ReadHeader(SkillDir);
    if isempty(regexp(SkillName, '^[a-z0-9]+(-[a-z0-9]+)*$', 'once')) || (length(SkillName) > 64)
        errMsg = ['Invalid name: "' SkillName '".' 10 'The name of the folder must contain only lowercase letters, numbers and dashes.'];
    elseif isempty(name) || isempty(description)
        errMsg = ['The file SKILL.md must start with a header:' 10 '---' 10 'name: ' SkillName 10 'description: what the skill contains, and when to use it' 10 '---'];
    elseif ~strcmp(name, SkillName)
        errMsg = ['The name in the file SKILL.md ("' name '") must be the same as the name of the folder ("' SkillName '").'];
    elseif any(strcmp(SkillName, {List(WorkDir).name})) || isdir(bst_fullfile(WorkDir, 'skills', SkillName))
        errMsg = ['The skill "' SkillName '" already exists.' 10 'To replace it, delete first its folder in: ' bst_fullfile(WorkDir, 'skills')];
    end
end


%% ===== ADD =====
% A skill can contain instructions or programs that the user does not want: everything is displayed before copying it
function Add() %#ok<DEFNU>
    WorkDir = bst_get('UserAssistantDir');
    SkillDir = java_getfile('open', 'Select the folder of the skill (it contains a file SKILL.md)', [], 'single', 'dirs', {{'*'}, 'Folder of a skill', 'SKILL'}, 1);
    if isempty(SkillDir)
        return;
    end
    SkillDir = regexprep(char(SkillDir), '[\\/]+$', '');
    errMsg = CheckSkill(SkillDir, WorkDir);
    if ~isempty(errMsg)
        java_dialog('error', errMsg, 'Add a skill');
        return;
    end
    % Text of the skill and list of the other files
    Files = cellfun(@(f)f(length(SkillDir)+2:end), ListFiles(SkillDir, ''), 'UniformOutput', 0);
    Files = Files(~strcmp(Files, 'SKILL.md'));
    strFiles = '';
    if ~isempty(Files)
        strFiles = ['OTHER FILES OF THE SKILL (not displayed, they can contain programs):' 10 sprintf('  %s\n', Files{:}) 10];
    end
    jText = java_create('javax.swing.JTextArea', 'Ljava.lang.String;', [strFiles 'SKILL.md:' 10 10 ReadFile(bst_fullfile(SkillDir, 'SKILL.md'))]);
    jText.setEditable(0);
    jText.setLineWrap(1);
    jText.setWrapStyleWord(1);
    jText.setCaretPosition(0);
    jScroll = java_create('javax.swing.JScrollPane', 'Ljava.awt.Component;', jText);
    jScroll.setPreferredSize(java.awt.Dimension(700, 450));
    jPanel = java_create('javax.swing.JPanel', 'Ljava.awt.LayoutManager;', java.awt.BorderLayout(0, 10));
    jPanel.add(javax.swing.JLabel(['<HTML><B>The assistant will follow these instructions.</B> Read them, and add only the skills of people you trust.<BR>' ...
        'Add this skill to the assistant?']), java.awt.BorderLayout.NORTH);
    jPanel.add(jScroll, java.awt.BorderLayout.CENTER);
    if ~java_dialog('confirm', jPanel, ['Add the skill: ' GetDirName(SkillDir)])
        return;
    end
    errMsg = Install(SkillDir, WorkDir);
    if ~isempty(errMsg)
        java_dialog('error', errMsg, 'Add a skill');
    else
        java_dialog('msgbox', ['The skill "' GetDirName(SkillDir) '" was added.' 10 10 'It is available in the next conversation (button "+" of the Assistant tab).'], 'Add a skill');
    end
end


%% ===== MENU =====
function AddMenu(jMenu) %#ok<DEFNU>
    import org.brainstorm.icon.*;
    WorkDir = bst_get('UserAssistantDir');
    Update(WorkDir);
    sSkills = List(WorkDir);
    jSub = gui_component('Menu', jMenu, [], 'Skills', IconLoader.ICON_EDIT, [], [], []);
    for isBrainstorm = [1 0]
        for s = sSkills([sSkills.isBrainstorm] == isBrainstorm)
            gui_component('MenuItem', jSub, [], s.name, [], ['<HTML><TABLE WIDTH=400><TR><TD>' strrep(strrep(s.description, '&', '&amp;'), '<', '&lt;') '</TD></TR></TABLE>'], ...
                @(h,ev)view_text(bst_fullfile(s.dir, 'SKILL.md'), ['Skill: ' s.name], 1));
        end
    end
    jSub.addSeparator();
    gui_component('MenuItem', jSub, [], 'What are skills?', IconLoader.ICON_EDIT, 'How they work, and how to write your own', @(h,ev)bst_call(@Help));
    gui_component('MenuItem', jSub, [], 'Add a skill...', IconLoader.ICON_FOLDER_NEW, 'Give the assistant a guide written by you or your lab', @(h,ev)bst_call(@Add));
    gui_component('MenuItem', jSub, [], 'Open the folder of my skills', IconLoader.ICON_FOLDER_OPEN, 'To modify or delete the skills that you added', @(h,ev)bst_which(bst_fullfile(WorkDir, 'skills'), 'explorer'));
end


%% ===== HELP =====
function Help()
    HelpFile = bst_fullfile(bst_get('BrainstormDocDir'), 'assistant', 'assistant_help.txt');
    % Section of the user guide, until the title of the next one
    txt = regexp(strrep(ReadFile(HelpFile), char(13), ''), '\n\d+\. (SKILLS.*?)\n+\d+\. [A-Z ]{4}', 'tokens', 'once');
    if ~isempty(txt)
        view_text(txt{1}, 'Brainstorm assistant: Skills');
    else
        view_text(HelpFile, 'Brainstorm assistant: User guide', 1);
    end
end


%% ===== CHECK =====
% Find in the skills the names that do not exist in the code of this version of Brainstorm: functions, sub-functions, processes, options of the processes
% Returns a cell-array of strings, empty if everything is correct
function errList = Check() %#ok<DEFNU>
    errList = {};
    % All the functions of Brainstorm
    AllFiles = ListFiles(bst_fullfile(bst_get('BrainstormHomeDir'), 'toolbox'), '.m');
    [tmp, AllNames] = cellfun(@bst_fileparts, AllFiles, 'UniformOutput', 0); %#ok<ASGLU>
    MdFiles = ListFiles(bst_fullfile(bst_get('BrainstormDocDir'), 'assistant', 'skills'), '.md');
    for iFile = 1:length(MdFiles)
        str = ReadFile(MdFiles{iFile});
        [tmp, fBase, fExt] = bst_fileparts(MdFiles{iFile}); %#ok<ASGLU>
        prefix = [GetDirName(strrep(bst_fileparts(MdFiles{iFile}), [filesep 'references'], '')) '/' fBase fExt ': '];
        % Functions and processes (not the variables, the fields and the patterns: "name =", "name.", "name_*")
        names = regexp(str, '(?<![\w./])(?:bst|db|import|export|in|out|view|panel|figure|mri|tess|channel|file|cs|gui|script|tutorial|process|java)_[a-zA-Z]\w*(?![\w*<]|\.\w| *=)', 'match');
        names = unique(names(~ismember(names, AllNames)));
        for i = 1:length(names)
            errList{end+1} = [prefix 'function ' names{i}]; %#ok<AGROW>
        end
        % Sub-functions: panel_ieeg('SortContactLocs', ...), and properties: bst_get('Subject', ...)
        calls = regexp(str, '(?<![\w.])((?:bst|panel|figure|gui)_\w+)\(''(\w+)''', 'tokens');
        for i = 1:length(calls)
            iFcn = find(strcmp(calls{i}{1}, AllNames), 1);
            if ~isempty(iFcn)
                code = ReadFile(AllFiles{iFcn});
                if isempty(regexp(code, ['function [^\n%]*\<' calls{i}{2} '\>'], 'once')) && isempty(strfind(code, ['''' calls{i}{2} '''']))
                    errList{end+1} = [prefix calls{i}{1} '(''' calls{i}{2} ''')']; %#ok<AGROW>
                end
            end
        end
        % Options: bst_process('CallProcess', 'process_name', sFiles, [], 'option', value, ...)
        iStart = strfind(str, '''CallProcess''');
        for i = 1:length(iStart)
            args = SplitArguments(str(iStart(i):end));
            iFcn = find(strcmp(strrep(args{min(2,end)}, '''', ''), AllNames), 1);
            if isempty(iFcn)
                continue;
            end
            code = ReadFile(AllFiles{iFcn});
            for j = 5:2:length(args)
                optName = strrep(args{j}, '''', '');
                if (args{j}(1) == '''') && isempty(regexpi(code, ['options\.' optName '\>'], 'once'))
                    errList{end+1} = [prefix AllNames{iFcn} ', option ' optName]; %#ok<AGROW>
                end
            end
        end
    end
    errList = unique(errList);
end

% Split the arguments of a function call, until its closing parenthesis
function args = SplitArguments(str)
    str = regexprep(str, '\.\.\.[^\n]*\n', ' ');
    args = {''};
    depth = 0;
    isStr = 0;
    for c = str
        if (c == '''')
            isStr = ~isStr;
        elseif ~isStr && any(c == '([{')
            depth = depth + 1;
        elseif ~isStr && any(c == ')]}')
            depth = depth - 1;
            if (depth < 0)
                break;
            end
        elseif ~isStr && (depth == 0) && (c == ',')
            args{end+1} = ''; %#ok<AGROW>
            continue;
        end
        args{end}(end+1) = c;
    end
    args = cellfun(@strtrim, args, 'UniformOutput', 0);
    args(cellfun(@isempty, args)) = {' '};
end


%% ===== HELPERS =====
% Name and description, at the beginning of the file SKILL.md. Empty if the header is not valid
function [name, description] = ReadHeader(SkillDir)
    name = '';
    description = '';
    header = regexp(ReadFile(bst_fullfile(SkillDir, 'SKILL.md')), '^\s*---\n(.*?)\n---', 'tokens', 'once');
    if ~isempty(header)
        % The description can continue on the next lines, if they start with spaces
        val = regexp(header{1}, '(?:^|\n)name: *([^\n]*)', 'tokens', 'once');
        if ~isempty(val)
            name = regexprep(strtrim(val{1}), '^["'']|["'']$', '');
        end
        val = regexp(header{1}, '(?:^|\n)description: *(?:[>|]-?)?([^\n]*(?:\n +[^\n]*)*)', 'tokens', 'once');
        if ~isempty(val)
            description = regexprep(strtrim(regexprep(val{1}, '\s+', ' ')), '^["'']|["'']$', '');
        end
    end
end

% Folders that contain a file SKILL.md
function Dirs = ListDirs(RootDir)
    Dirs = {};
    d = dir(RootDir);
    for i = 1:length(d)
        if d(i).isdir && (d(i).name(1) ~= '.') && file_exist(bst_fullfile(RootDir, d(i).name, 'SKILL.md'))
            Dirs{end+1} = bst_fullfile(RootDir, d(i).name); %#ok<AGROW>
        end
    end
end

function name = GetDirName(DirName)
    [tmp, name, ext] = bst_fileparts(DirName); %#ok<ASGLU>
    name = [name ext];
end

% All the files of a folder and its subfolders
function Files = ListFiles(RootDir, ext)
    Files = {};
    d = dir(RootDir);
    for i = 1:length(d)
        FileName = bst_fullfile(RootDir, d(i).name);
        if d(i).isdir && ~any(strcmp(d(i).name, {'.', '..'}))
            Files = [Files, ListFiles(FileName, ext)]; %#ok<AGROW>
        elseif ~d(i).isdir && (isempty(ext) || ((length(d(i).name) > length(ext)) && strcmp(d(i).name(end-length(ext)+1:end), ext)))
            Files{end+1} = FileName; %#ok<AGROW>
        end
    end
end

% Same files with the same contents
function isSame = IsSameDir(SrcDir, DestDir, marker)
    SrcFiles  = sort(strrep(ListFiles(SrcDir, ''), SrcDir, ''));
    DestFiles = sort(strrep(ListFiles(DestDir, ''), DestDir, ''));
    DestFiles(strcmp(DestFiles, [filesep marker])) = [];
    isSame = isequal(SrcFiles, DestFiles) && all(cellfun(@(f)isequal(ReadBytes([SrcDir f]), ReadBytes([DestDir f])), SrcFiles));
end

function bytes = ReadBytes(FileName)
    fid = fopen(FileName, 'r');
    if (fid < 0)
        error(['Cannot open file: ' FileName]);
    end
    bytes = fread(fid, [1, Inf], '*uint8');
    fclose(fid);
end

function str = ReadFile(FileName)
    str = strrep(native2unicode(ReadBytes(FileName), 'UTF-8'), char([13 10]), char(10));
end
