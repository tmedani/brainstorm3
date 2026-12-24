function varargout = bst_web_sync(varargin)
% BST_WEB_SYNC: The same database is open in two Brainstorm: desktop and web interface, or two web interfaces.
%
% USAGE:  isStart = bst_web_sync('AskStart')          : Question before the start, if another Brainstorm may be open
%                   bst_web_sync('AskReload')         : After the start, if the last Brainstorm was not closed correctly
%                   bst_web_sync('Update')            : Remember the date of the files that were just read
%      isConflict = bst_web_sync('IsConflict', iProtocol) : True if another Brainstorm saved this protocol
%                   bst_web_sync('Saved', iProtocol)  : This protocol was just saved
%          BstMat = bst_web_sync('Merge', BstMat)     : Add the preferences and the protocols saved by another Brainstorm
%                   bst_web_sync('Merged', BstMat)    : The preferences were just saved
%        isCancel = bst_web_sync('Solve', isClosing)  : Ask the user what to do with the protocols saved by another Brainstorm
%           names = bst_web_sync('GetNotSaved')       : What db_save.m could not write
%       isChanged = bst_web_sync('IsDbChanged')       : Preferences, montages, pipelines... different from the file
%                   bst_web_sync('ReadRecovery')      : Before the start: protocols that could not be saved in their folder...
%                   bst_web_sync('Recover')           : ...and after it: they must still be saved
%                   bst_web_sync('Final', isFinal)    : Last save of bst_exit.m: do not write again what was just checked
%                   bst_web_sync('CheckExit')         : After bst_exit.m: check the preferences
%
% DESCRIPTION:
%     Each Brainstorm has a copy of the database in memory, and saves this copy in protocol.mat and brainstorm.mat.
%     Without any test, the last one that saves removes the changes of the other one from these files.
%     The recordings and the results are other files: they are never lost, "Reload" finds them.
%     The web interface compares the date of these files before it replaces them. The desktop interface does not.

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


%% ===== ASK START =====
function isStart = AskStart() %#ok<DEFNU>
    isStart = 1;
    s = State();
    sStart = bst_web_open('ReadStart');
    s('isCrash') = strcmp(sStart.state, 'closed'); %#ok<NASGU>
    switch (sStart.state)
        case {'none', 'closed'}
            return;
        case 'open'
            msg = sprintf('Be careful: this database is already open in the %s (MATLAB process %d, started on %s).', sStart.name, sStart.pid, sStart.date);
        otherwise
            msg = 'Brainstorm is already open in another window, or it was not closed correctly.';
            if ~isempty(sStart.host) && ~strcmpi(sStart.host, 'Unknown')
                msg = [msg 10 'It was started on ' sStart.date ', on the computer ' sStart.host '.'];
            end
    end
    res = bst_web_ask('question', [msg 10 10 ...
        'You can work with the same database in two windows, but not on the same protocol at the same time: ' ...
        'each window keeps its own list of files. If the list of a protocol is not up to date: right-click on the protocol > Reload.' 10 10 ...
        'Start the web interface now?'], 'Brainstorm already open', {'Start', 'Cancel'}, 'Start');
    isStart = strcmp(res, 'Start');
end

% Same question as in bst_startup.m, after a start
function AskReload() %#ok<DEFNU>
    global GlobalData;
    s = State();
    if ~s('isCrash') || (GlobalData.DataBase.iProtocol < 1)
        return;
    end
    s('isCrash') = false; %#ok<NASGU>
    if java_dialog('confirm', ['Brainstorm was not closed properly, some modifications to the current' 10 ...
            'protocol might not have been saved properly in the database.' 10 10 'Reload the current protocol?'], 'Brainstorm was not closed')
        db_reload_database(GlobalData.DataBase.iProtocol);
    end
end


%% ===== STATE =====
% Files that this Brainstorm read or wrote: folder of the protocol => date and size
function s = State()
    persistent sState;
    if isempty(sState)
        sState = containers.Map('KeyType', 'char', 'ValueType', 'any');
        sState('files')     = containers.Map('KeyType', 'char', 'ValueType', 'any');
        sState('content')   = containers.Map('KeyType', 'char', 'ValueType', 'any');
        sState('later')     = containers.Map('KeyType', 'char', 'ValueType', 'any');
        sState('recovery')  = containers.Map('KeyType', 'char', 'ValueType', 'any');
        sState('isFinal')   = false;
        sState('last')      = [];
        sState('base')      = [];
        sState('isDbSaved') = true;
        sState('isCrash')   = false;
    end
    s = sState;
end

% The file contains all these values: false if it was not written, or not completely
function isSame = IsSameFile(fileName, sMat)
    isSame = false;
    try
        saved = load(fileName);
        for name = fieldnames(sMat)'
            if ~isfield(saved, name{1}) || ~isequaln(saved.(name{1}), sMat.(name{1}))
                return;
            end
        end
        isSame = true;
    catch
    end
end

% Date and size of a file, [] if it does not exist
function sign = GetSignature(fileName)
    d = dir(fileName);
    if (length(d) == 1)
        sign = [d.datenum, d.bytes];
    else
        sign = [];
    end
end

function fileName = GetFile(iProtocol)
    global GlobalData;
    fileName = bst_fullfile(GlobalData.DataBase.ProtocolInfo(iProtocol).STUDIES, 'protocol.mat');
end

% The other Brainstorm may be writing this file: a file that is not complete is read without any error, but the last fields are missing
function sMat = ReadFile(fileName, lastField)
    sMat = [];
    for i = 1:20
        sign = GetSignature(fileName);
        try
            sMat = load(fileName);
        catch
            sMat = [];
        end
        if isfield(sMat, lastField) && isequal(sign, GetSignature(fileName))
            return;
        end
        pause(0.25);
    end
end

function content = GetContent(iProtocol)
    global GlobalData;
    content = ToContent(GlobalData.DataBase.ProtocolSubjects(iProtocol), GlobalData.DataBase.ProtocolStudies(iProtocol), GlobalData.DataBase.ProtocolInfo(iProtocol));
end

% The files, and the two options of the protocol that db_load_protocol.m reads
function content = ToContent(sSubjects, sStudies, sInfo)
    content = {sSubjects, sStudies, [], []};
    if isfield(sInfo, 'UseDefaultAnat') && ~isempty(sInfo.UseDefaultAnat)
        content{3} = double(sInfo.UseDefaultAnat);
    end
    if isfield(sInfo, 'UseDefaultChannel') && ~isempty(sInfo.UseDefaultChannel)
        content{4} = double(sInfo.UseDefaultChannel);
    end
end


%% ===== UPDATE =====
% After each command: protocols that were loaded or unloaded
function Update()
    global GlobalData;
    s = State();
    files = s('files');
    content = s('content');
    DbFile = bst_get('BrainstormDbFile');
    if isempty(s('base')) && file_exist(DbFile)
        files(DbFile) = GetSignature(DbFile);
        s('base') = ReadFile(DbFile, 'Searches');
    end
    for i = 1:length(GlobalData.DataBase.ProtocolInfo)
        fileName = GetFile(i);
        if ~GlobalData.DataBase.isProtocolLoaded(i)
            if files.isKey(fileName)
                files.remove(fileName);
                content.remove(fileName);
            end
        elseif ~files.isKey(fileName)
            files(fileName) = GetSignature(fileName);
            content(fileName) = GetContent(i);
        end
    end
end

% bst_save.m does not return any error when the user clicks on "Cancel": check the file
function isSaved = Saved(iProtocol, ProtocolMat) %#ok<DEFNU>
    s = State();
    files = s('files');
    content = s('content');
    fileName = GetFile(iProtocol);
    % All the values: the dates are not enough, a file can be old or not complete
    isSaved = IsSameFile(fileName, ProtocolMat);
    % A folder that is not available now can come back with the same file: this is not another Brainstorm
    sign = GetSignature(fileName);
    if ~isempty(sign)
        files(fileName) = sign;
    end
    if isSaved
        content(fileName) = GetContent(iProtocol);
    else
        % Not in any file
        content(fileName) = {};
    end
end


%% ===== NOT SAVED =====
% Protocols that db_save.m could not write
function names = GetNotSaved() %#ok<DEFNU>
    global GlobalData;
    s = State();
    files = s('files');
    content = s('content');
    names = {};
    if isequal(s('isDbSaved'), false)
        names = {'preferences'};
    end
    for i = 1:length(GlobalData.DataBase.ProtocolInfo)
        fileName = GetFile(i);
        % Read-only protocols are never saved
        if GlobalData.DataBase.isProtocolLoaded(i) && GlobalData.DataBase.isProtocolModified(i) && files.isKey(fileName) ...
                && (~file_exist(fileName) || file_attrib(fileName, 'w')) && ~IsConflict(i) && ~isequaln(content(fileName), GetContent(i))
            names{end+1} = ['protocol "' GlobalData.DataBase.ProtocolInfo(i).Comment '"']; %#ok<AGROW>
        end
    end
end


%% ===== CONFLICT =====
% Called by db_save.m, maybe in the middle of another function: no question here
function isConflict = IsConflict(iProtocol)
    s = State();
    files = s('files');
    fileName = GetFile(iProtocol);
    sign = GetSignature(fileName);
    isConflict = files.isKey(fileName) && ~isempty(sign) && ~isequal(files(fileName), sign);
    % Last save of bst_exit.m, after all the checks: a file that is already correct is not written again
    if ~isConflict && s('isFinal')
        content = s('content');
        isConflict = content.isKey(fileName) && isequaln(content(fileName), GetContent(iProtocol)) && ~isempty(sign);
    end
end


%% ===== CLOSING =====
function Final(isFinal) %#ok<DEFNU>
    s = State();
    s('isFinal') = logical(isFinal); %#ok<NASGU>
end

% After bst_exit.m: the preferences are the only file that it wrote. Nothing else exists anymore, except the last values.
function CheckExit() %#ok<DEFNU>
    s = State();
    s('isFinal') = false;
    last = s('last');
    while ~s('isDbSaved') && ~isempty(last)
        BstMat = last.BstMat;
        try
            save(last.fileName, '-struct', 'BstMat', '-v7');
        catch ME
            disp(['BST> Error: ' ME.message]);
        end
        s('isDbSaved') = IsSameFile(last.fileName, BstMat);
        if ~s('isDbSaved') && ~strcmp(bst_web_ask('question', ['The preferences could not be saved:' 10 last.fileName 10 10 ...
                'Your protocols and your files are saved. Check the free space on the disk, and try again.'], 'Preferences not saved', {'Try again', 'Close'}, 'Close'), 'Try again')
            return;
        end
    end
end


%% ===== PREFERENCES CHANGED =====
% Preferences, colormaps, montages, pipelines, searches, list of protocols: a change does not modify any protocol
function isChanged = IsDbChanged() %#ok<DEFNU>
    global GlobalData;
    s = State();
    base = s('base');
    % Same as in db_save.m
    now = struct('Colormaps', {GlobalData.Colormaps}, 'ChannelMontages', {GlobalData.ChannelMontages}, 'Pipelines', {GlobalData.Processes.Pipelines}, ...
        'Preferences', {GlobalData.Preferences}, 'Searches', {GlobalData.DataBase.Searches.All});
    now.Preferences.TopoLayoutOptions.TimeWindow = [];
    isChanged = ~s('isDbSaved') || ~isstruct(base);
    for name = fieldnames(now)'
        isChanged = isChanged || ~isfield(base, name{1}) || ~isequaln(base.(name{1}), now.(name{1}));
    end
    % Protocols created, renamed or detached: the other values of ProtocolInfo change at each selection of a file
    isChanged = isChanged || ~isfield(base, 'ProtocolsListInfo') || ~isequal(GetProtocols(base.ProtocolsListInfo), GetProtocols(GlobalData.DataBase.ProtocolInfo));
end

function list = GetProtocols(sInfo)
    list = {};
    if ~isempty(sInfo)
        list = [{sInfo.Comment}, {sInfo.STUDIES}, {sInfo.SUBJECTS}];
    end
end


%% ===== RECOVERY =====
% When a protocol cannot be written in its folder (read-only), db_save.m keeps its list of files in brainstorm.mat.
% bst_startup.m reads it, but as a protocol without modification: the next save would delete this only copy.
function ReadRecovery() %#ok<DEFNU>
    s = State();
    recovery = s('recovery');
    DbFile = fullfile(bst_get('BrainstormUserDir'), 'brainstorm.mat');
    if ~file_exist(DbFile)
        return;
    end
    try
        sMat = load(DbFile);
        for i = find(sMat.isProtocolLoaded(:)')
            folder = sMat.ProtocolsListInfo(i).STUDIES;
            % File on which this copy is based. Not known if the desktop version saved the preferences
            sign = [];
            if isfield(sMat, 'ProtocolsListFiles') && ismember(folder, sMat.ProtocolsListFiles(:,1))
                sign = sMat.ProtocolsListFiles{strcmp(sMat.ProtocolsListFiles(:,1), folder), 2};
            end
            recovery(folder) = {sMat.ProtocolsListSubjects(i), sMat.ProtocolsListStudies(i), sign};
        end
    catch
        % File that does not exist yet, or from an old version: nothing to recover
    end
end

function Recover() %#ok<DEFNU>
    global GlobalData;
    s = State();
    files    = s('files');
    content  = s('content');
    recovery = s('recovery');
    for i = 1:length(GlobalData.DataBase.ProtocolInfo)
        folder = GlobalData.DataBase.ProtocolInfo(i).STUDIES;
        if ~recovery.isKey(folder) || ~GlobalData.DataBase.isProtocolLoaded(i)
            continue;
        end
        copyMat  = recovery(folder);
        fileName = GetFile(i);
        sMat = [];
        if file_exist(fileName)
            sMat = ReadFile(fileName, 'LastAccessUserDir');
        end
        % Already in the file, or the file was read again by bst_startup.m
        if all(isfield(sMat, {'ProtocolInfo', 'ProtocolSubjects', 'ProtocolStudies'})) && isequaln(ToContent(sMat.ProtocolSubjects, sMat.ProtocolStudies, sMat.ProtocolInfo), GetContent(i))
            continue;
        end
        GlobalData.DataBase.isProtocolModified(i) = 1;
        content(fileName) = {};
        % The file was written by another user or another Brainstorm: the user chooses, see Solve().
        % The date of the preferences is not used: they are also saved after the change of the other Brainstorm
        sign = GetSignature(fileName);
        if ~isempty(sign) && ~isequal(sign, copyMat{3})
            files(fileName) = [0, 0];
        end
    end
end


%% ===== SOLVE CONFLICTS =====
% Between two commands, or before closing Brainstorm
% INPUT:  isClosing : The user cannot decide later
% OUTPUT: isCancel  : The user canceled in "Save modifications?"
function isCancel = Solve(isClosing) %#ok<DEFNU>
    global GlobalData;
    isCancel = 0;
    s = State();
    files = s('files');
    content = s('content');
    later = s('later');
    for i = 1:length(GlobalData.DataBase.ProtocolInfo)
        if ~GlobalData.DataBase.isProtocolLoaded(i) || ~IsConflict(i)
            continue;
        end
        fileName  = GetFile(i);
        % isProtocolModified is also true when another folder was only selected
        isChanged = GlobalData.DataBase.isProtocolModified(i) && ~isequaln(content(fileName), GetContent(i));
        sign      = GetSignature(fileName);
        % Nothing to save here
        if isClosing && ~isChanged
            continue;
        end
        % The user already answered "Later" for this version
        if ~isClosing && later.isKey(fileName) && isequal(later(fileName), sign)
            continue;
        end
        msg = ['Another Brainstorm saved the protocol "' GlobalData.DataBase.ProtocolInfo(i).Comment '".' 10 10];
        if isChanged
            msg = [msg 'You also modified it here. "Reload" reads all the files of the protocol again: the work of both windows is kept. ' ...
                '"Replace" saves only the list of files of this window.'];
            buttons = {'Reload', 'Replace', 'Later'};
        else
            msg = [msg '"Reload" displays the new version.'];
            buttons = {'Reload', 'Later'};
        end
        % If nobody answers: the choice that does not lose anything
        if isClosing
            buttons = buttons(1:end-1);
            default = 'Reload';
        else
            msg = [msg ' The figures are closed.'];
            default = 'Later';
        end
        res = java_dialog('question', msg, 'Protocol modified', [], buttons, default);
        if isequal(res, 'Reload')
            isCancel = isequal(bst_memory('UnloadAll', 'Forced'), 1);
            if isCancel
                return;
            end
            % The date before reading the files: the other window can continue to save
            files(fileName) = GetSignature(fileName);
            ReadFile(fileName, 'LastAccessUserDir');
            if isChanged
                iProtocol = GlobalData.DataBase.iProtocol;
                db_reload_database(i);
                GlobalData.DataBase.isProtocolModified(i) = 1;
                % Not in any file yet
                content(fileName) = {};
                if (iProtocol ~= GlobalData.DataBase.iProtocol)
                    gui_brainstorm('SetCurrentProtocol', iProtocol);
                end
            else
                db_load_protocol(i);
                content(fileName) = GetContent(i);
            end
            panel_protocols('UpdateTree');
        elseif isequal(res, 'Replace')
            files(fileName) = sign;
        else
            % Ask again only if the file changes again, or when Brainstorm closes
            later(fileName) = sign;
        end
    end
end


%% ===== PREFERENCES =====
% Another Brainstorm saved its preferences: keep them, except for the ones that were modified here
function BstMat = Merge(BstMat) %#ok<DEFNU>
    global GlobalData;
    s = State();
    files  = s('files');
    base   = s('base');
    DbFile = bst_get('BrainstormDbFile');
    % Registration of the desktop version: never changed here, keep the last value of the file
    if isstruct(base) && isfield(base, 'CloneLock')
        BstMat.CloneLock = base.CloneLock;
    end
    % Protocols that stay in this file (read-only folder): version of protocol.mat on which they are based, see Recover()
    BstMat.ProtocolsListFiles = cell(0, 2);
    for i = find(BstMat.isProtocolLoaded(:)')
        fileName = GetFile(i);
        if files.isKey(fileName)
            BstMat.ProtocolsListFiles(end+1, :) = {BstMat.ProtocolsListInfo(i).STUDIES, files(fileName)};
        end
    end
    if isempty(base) || ~files.isKey(DbFile) || ~file_exist(DbFile) || isequal(files(DbFile), GetSignature(DbFile))
        return;
    end
    other = ReadFile(DbFile, 'Searches');
    if ~all(isfield(other, {'Preferences', 'ProtocolsListInfo'})) || ~all(isfield(base, {'Preferences', 'ProtocolsListInfo'}))
        return;
    end
    disp('BST> The preferences were saved by another Brainstorm: the two versions are merged.');
    % General options
    for name = {'Colormaps', 'ChannelMontages', 'Pipelines', 'Searches', 'CloneLock'}
        BstMat = KeepOther(BstMat, base, other, name{1});
    end
    % Changed in the two windows: compare each element
    if all(cellfun(@(c)isfield(c, 'Colormaps') && isstruct(c.Colormaps), {BstMat, base, other}))
        for name = fieldnames(other.Colormaps)'
            BstMat.Colormaps = KeepOther(BstMat.Colormaps, base.Colormaps, other.Colormaps, name{1});
        end
    end
    if isstruct(BstMat.ChannelMontages) && isfield(other, 'ChannelMontages') && isfield(base, 'ChannelMontages')
        BstMat.ChannelMontages.Montages = MergeLists(BstMat.ChannelMontages.Montages, base.ChannelMontages.Montages, other.ChannelMontages.Montages);
    end
    for name = {'Pipelines', 'Searches'}
        if isfield(other, name{1}) && isfield(base, name{1})
            BstMat.(name{1}) = MergeLists(BstMat.(name{1}), base.(name{1}), other.(name{1}));
        end
    end
    old = BstMat.Preferences;
    for name = fieldnames(other.Preferences)'
        BstMat.Preferences = KeepOther(BstMat.Preferences, base.Preferences, other.Preferences, name{1});
        if isfield(BstMat.Preferences, name{1}) && (~isfield(old, name{1}) || ~isequaln(old.(name{1}), BstMat.Preferences.(name{1})))
            GlobalData.Preferences.(name{1}) = BstMat.Preferences.(name{1});
        end
    end
    GlobalData.Colormaps = BstMat.Colormaps;
    GlobalData.ChannelMontages = BstMat.ChannelMontages;
    GlobalData.Processes.Pipelines = BstMat.Pipelines;
    GlobalData.DataBase.Searches.All = BstMat.Searches;
    % Protocols renamed in the other window, and not here
    for i = 1:length(BstMat.ProtocolsListInfo)
        sInfo  = BstMat.ProtocolsListInfo(i);
        iBase  = FindProtocol(base.ProtocolsListInfo,  sInfo.STUDIES);
        iOther = FindProtocol(other.ProtocolsListInfo, sInfo.STUDIES);
        if (length(iBase) == 1) && (length(iOther) == 1) && strcmp(sInfo.Comment, base.ProtocolsListInfo(iBase).Comment)
            BstMat.ProtocolsListInfo(i).Comment = other.ProtocolsListInfo(iOther).Comment;
            GlobalData.DataBase.ProtocolInfo(i).Comment = other.ProtocolsListInfo(iOther).Comment;
        end
    end
    % New protocols
    known = {};
    for list = {BstMat.ProtocolsListInfo, base.ProtocolsListInfo}
        if ~isempty(list{1})
            known = [known, {list{1}.STUDIES}]; %#ok<AGROW>
        end
    end
    for i = 1:length(other.ProtocolsListInfo)
        if ismember(other.ProtocolsListInfo(i).STUDIES, known)
            continue;
        end
        sNew = struct_copy_fields(db_template('ProtocolInfo'), other.ProtocolsListInfo(i), 1);
        n = length(BstMat.ProtocolsListInfo) + 1;
        BstMat.ProtocolsListInfo     = AddItem(BstMat.ProtocolsListInfo, sNew);
        BstMat.ProtocolsListSubjects = AddItem(BstMat.ProtocolsListSubjects, db_template('ProtocolSubjects'));
        BstMat.ProtocolsListStudies  = AddItem(BstMat.ProtocolsListStudies,  db_template('ProtocolStudies'));
        BstMat.isProtocolLoaded(n)   = 0;
        GlobalData.DataBase.ProtocolInfo     = AddItem(GlobalData.DataBase.ProtocolInfo, sNew);
        GlobalData.DataBase.ProtocolSubjects = AddItem(GlobalData.DataBase.ProtocolSubjects, db_template('ProtocolSubjects'));
        GlobalData.DataBase.ProtocolStudies  = AddItem(GlobalData.DataBase.ProtocolStudies,  db_template('ProtocolStudies'));
        GlobalData.DataBase.isProtocolLoaded(n)   = 0;
        GlobalData.DataBase.isProtocolModified(n) = 0;
    end
end

function i = FindProtocol(list, STUDIES)
    i = [];
    if ~isempty(list)
        i = find(strcmp({list.STUDIES}, STUDIES));
    end
end

% Adds one element to a list of structures, that may be empty
function list = AddItem(list, item)
    if isempty(list)
        list = item;
    else
        list(end+1) = struct_fix(list(1), item);
    end
end

% Montages, pipelines or searches that were created, changed or deleted in the other window.
% If the same element was changed in the two windows, the one of this window stays.
function mine = MergeLists(mine, base, other)
    [mineNames, baseNames, otherNames] = deal(GetNames(mine), GetNames(base), GetNames(other));
    isRemoved = false(1, length(mine));
    for i = 1:length(mineNames)
        iBase  = find(strcmp(baseNames,  mineNames{i}));
        iOther = find(strcmp(otherNames, mineNames{i}));
        % Changed here, or created here, or the name is not enough to find it
        if (length(iBase) ~= 1) || (length(iOther) > 1) || ~isequaln(mine(i), struct_fix(mine(i), base(iBase)))
            continue;
        elseif isempty(iOther)
            isRemoved(i) = true;
        else
            mine(i) = struct_fix(mine(i), other(iOther));
        end
    end
    mine(isRemoved) = [];
    % New ones. The ones that were deleted here are not added again
    for i = find(~ismember(otherNames, [mineNames, baseNames]))
        mine = AddItem(mine, other(i));
    end
end

function names = GetNames(list)
    names = {};
    if isstruct(list) && isfield(list, 'Name')
        names = cellfun(@char, {list.Name}, 'UniformOutput', 0);
    end
end

function mine = KeepOther(mine, base, other, name)
    if isfield(other, name) && isfield(base, name) && isfield(mine, name) && isequaln(mine.(name), base.(name))
        mine.(name) = other.(name);
    elseif isfield(other, name) && ~isfield(mine, name) && ~isfield(base, name)
        mine.(name) = other.(name);
    end
end

function Merged(BstMat) %#ok<DEFNU>
    s = State();
    files  = s('files');
    DbFile = bst_get('BrainstormDbFile');
    s('isDbSaved') = IsSameFile(DbFile, BstMat);
    s('last') = struct('fileName', DbFile, 'BstMat', BstMat);
    if s('isDbSaved')
        s('base') = BstMat;
    end
    files(DbFile) = GetSignature(DbFile);
end
