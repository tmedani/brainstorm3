function varargout = bst_web_sync(varargin)
% BST_WEB_SYNC: The same database is open in two Brainstorm: desktop and web interface, or two web interfaces.
%
% USAGE:  isStart = bst_web_sync('AskStart')          : Question before the start, if another Brainstorm may be open
%                   bst_web_sync('Update')            : Remember the date of the files that were just read
%      isConflict = bst_web_sync('IsConflict', iProtocol) : True if another Brainstorm saved this protocol
%                   bst_web_sync('Saved', iProtocol)  : This protocol was just saved
%          BstMat = bst_web_sync('Merge', BstMat)     : Add the preferences and the protocols saved by another Brainstorm
%                   bst_web_sync('Merged', BstMat)    : The preferences were just saved
%        isCancel = bst_web_sync('Solve', isClosing)  : Ask the user what to do with the protocols saved by another Brainstorm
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
    if ~file_exist(fullfile(bst_get('BrainstormUserDir'), 'is_started.txt'))
        return;
    end
    res = bst_web_ask('question', ['Brainstorm is already open in another window, or it was not closed correctly.' 10 10 ...
        'You can work with the same database in two windows, but not on the same protocol at the same time: ' ...
        'each window keeps its own list of files. If the list of a protocol is not up to date: right-click on the protocol > Reload.' 10 10 ...
        'Start the web interface now?'], 'Brainstorm already open', {'Start', 'Cancel'}, 'Start');
    isStart = strcmp(res, 'Start');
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
        sState('dates')     = containers.Map('KeyType', 'char', 'ValueType', 'any');
        sState('base')      = [];
        sState('isDbSaved') = true;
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
    content = {GlobalData.DataBase.ProtocolSubjects(iProtocol), GlobalData.DataBase.ProtocolStudies(iProtocol)};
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
    try
        sMat = load(fileName, 'LastAccessDate', 'LastAccessUserDir');
    catch
        sMat = [];
    end
    isSaved = all(isfield(sMat, {'LastAccessDate', 'LastAccessUserDir'})) && isequal(sMat.LastAccessDate, ProtocolMat.LastAccessDate);
    % This date has no milliseconds: two saves in the same second have the same one
    dates = s('dates');
    if isSaved && dates.isKey(fileName) && isequal(dates(fileName), ProtocolMat.LastAccessDate)
        isSaved = IsSameFile(fileName, ProtocolMat);
    end
    dates(fileName) = ProtocolMat.LastAccessDate; %#ok<NASGU>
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
    if s('isDbSaved')
        s('base') = BstMat;
    end
    files(DbFile) = GetSignature(DbFile);
end
