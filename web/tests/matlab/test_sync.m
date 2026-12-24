function test_sync()
% TEST_SYNC: The preferences saved by two Brainstorm at the same time are merged, see bst_web_sync.m
%
% The file of the other Brainstorm is written by this function, and the preferences of this one are changed.
% Everything is done in the current database, without any browser: USE ONLY A COPY OF A DATABASE.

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

global GlobalData;
DbFile = bst_get('BrainstormDbFile');
bst_web_sync('Update');
db_save(1);

% ===== NEW ELEMENTS IN THE TWO WINDOWS =====
other = load(DbFile);
sMontage = GlobalData.ChannelMontages.Montages(end);
other.ChannelMontages.Montages = [other.ChannelMontages.Montages, Rename(sMontage, 'Montage of the other window')];
other.Searches  = struct('Name', 'Search of the other window', 'Search', []);
other.Pipelines = struct('Name', 'Pipeline of the other window', 'Processes', []);
sProtocol = other.ProtocolsListInfo(1);
sProtocol.Comment = 'Protocol of the other window';
sProtocol.STUDIES = [sProtocol.STUDIES '_other'];
other.ProtocolsListInfo = [other.ProtocolsListInfo, sProtocol];
nProtocols = length(GlobalData.DataBase.ProtocolInfo);
Write(DbFile, other);
GlobalData.ChannelMontages.Montages(end+1) = Rename(sMontage, 'Montage of this window');
GlobalData.DataBase.Searches.All = struct('Name', 'Search of this window', 'Search', []);
GlobalData.Processes.Pipelines   = struct('Name', 'Pipeline of this window', 'Processes', []);
db_save(1);
saved = load(DbFile);
for window = {'this', 'the other'}
    Check(ismember(['Montage of ' window{1} ' window'],  {saved.ChannelMontages.Montages.Name}), 'montages');
    Check(ismember(['Search of ' window{1} ' window'],   {saved.Searches.Name}), 'searches');
    Check(ismember(['Pipeline of ' window{1} ' window'], {saved.Pipelines.Name}), 'pipelines');
end
Check(length({saved.ChannelMontages.Montages.Name}) == length(unique({saved.ChannelMontages.Montages.Name})), 'Each montage only once');
Check(isequal({saved.ProtocolsListInfo.Comment}, {GlobalData.DataBase.ProtocolInfo.Comment}) && ...
    strcmp(GlobalData.DataBase.ProtocolInfo(nProtocols + 1).Comment, 'Protocol of the other window'), 'new protocol');

% ===== DELETED HERE, STILL IN THE OTHER WINDOW =====
other = load(DbFile);
other.Searches(end+1) = struct('Name', 'Second search', 'Search', []);
Write(DbFile, other);
GlobalData.DataBase.Searches.All(strcmp({GlobalData.DataBase.Searches.All.Name}, 'Search of this window')) = [];
db_save(1);
Check(isequal(sort({GlobalData.DataBase.Searches.All.Name}), {'Search of the other window', 'Second search'}), 'A search deleted here is not added again');

% ===== FIRST PROTOCOL =====
% No protocol here when the other window creates the first one
db = GlobalData.DataBase;
GlobalData.DataBase.ProtocolInfo       = [];
GlobalData.DataBase.ProtocolSubjects   = [];
GlobalData.DataBase.ProtocolStudies    = [];
GlobalData.DataBase.isProtocolLoaded   = [];
GlobalData.DataBase.isProtocolModified = [];
GlobalData.DataBase.iProtocol          = 0;
db_save(1);
other = load(DbFile);
Check(isempty(other.ProtocolsListInfo), 'empty database');
other.ProtocolsListInfo     = sProtocol;
other.ProtocolsListSubjects = db_template('ProtocolSubjects');
other.ProtocolsListStudies  = db_template('ProtocolStudies');
other.isProtocolLoaded      = 0;
Write(DbFile, other);
db_save(1);
Check(isequal({GlobalData.DataBase.ProtocolInfo.Comment}, {'Protocol of the other window'}), 'first protocol');
Check(isequal(GlobalData.DataBase.isProtocolLoaded, 0) && (length(GlobalData.DataBase.ProtocolStudies) == 1), 'lists of the first protocol');
GlobalData.DataBase = db;
db_save(1);
Check(isempty(bst_web_sync('GetNotSaved')), 'everything is saved');

% ===== DIFFERENT ELEMENTS CHANGED IN THE TWO WINDOWS =====
GlobalData.Processes.Pipelines = [Pipeline('A', 'old'), Pipeline('B', 'old'), Pipeline('C', 'old'), Pipeline('D', 'old')];
db_save(1);
other = load(DbFile);
other.Pipelines(strcmp({other.Pipelines.Name}, 'B')).Processes = 'new B';
other.Pipelines(strcmp({other.Pipelines.Name}, 'D')) = [];
Write(DbFile, other);
GlobalData.Processes.Pipelines(strcmp({GlobalData.Processes.Pipelines.Name}, 'A')).Processes = 'new A';
db_save(1);
saved = load(DbFile);
Check(isequal(sort({saved.Pipelines.Name}), {'A', 'B', 'C'}), 'A pipeline deleted in the other window, not changed here');
[tmp, iSort] = sort({saved.Pipelines.Name});
Check(isequal({saved.Pipelines(iSort).Processes}, {'new A', 'new B', 'old'}), 'One pipeline changed in each window');

% ===== FILE THAT IS NOT WRITTEN =====
% As after "Cancel" in bst_save.m: the old file is still there, only a pipeline is different
BstMat = saved;
BstMat.Pipelines(1).Processes = 'not written';
bst_web_sync('Merged', BstMat);
Check(isequal(bst_web_sync('GetNotSaved'), {'preferences'}), 'preferences not written');
bst_web_sync('Merged', rmfield(saved, 'Preferences'));
bst_web_sync('Merged', saved);
Check(isempty(bst_web_sync('GetNotSaved')), 'preferences written');
% Protocol: two saves in the same second
iProtocol = GlobalData.DataBase.iProtocol;
GlobalData.DataBase.isProtocolModified(iProtocol) = 1;
db_save(1);
ProtocolFile = bst_fullfile(GlobalData.DataBase.ProtocolInfo(iProtocol).STUDIES, 'protocol.mat');
ProtocolMat = load(ProtocolFile);
Check(bst_web_sync('Saved', iProtocol, ProtocolMat), 'protocol written');
ProtocolMat.ProtocolStudies.AnalysisStudy.Name = 'not written';
Check(~bst_web_sync('Saved', iProtocol, ProtocolMat), 'protocol not written');
% File that is not complete
sMat = load(ProtocolFile);
ProtocolMat = rmfield(sMat, 'LastAccessDate');
save(ProtocolFile, '-struct', 'ProtocolMat');
Check(~bst_web_sync('Saved', iProtocol, sMat), 'incomplete file');
db_save(1);
Check(isempty(bst_web_sync('GetNotSaved')), 'protocol saved again');

% ===== PROTOCOL THAT CANNOT BE WRITTEN ANYMORE =====
% db_save.m keeps its list of files in brainstorm.mat: nothing is lost
if isunix()
    comment = GlobalData.DataBase.ProtocolStudies(iProtocol).AnalysisStudy.Name;
    fileattrib(ProtocolFile, '-w');
    GlobalData.DataBase.ProtocolStudies(iProtocol).AnalysisStudy.Name = 'Read-only';
    db_save(1);
    saved = load(DbFile);
    fileattrib(ProtocolFile, '+w', 'u');
    Check(saved.isProtocolLoaded(iProtocol) && strcmp(saved.ProtocolsListStudies(iProtocol).AnalysisStudy.Name, 'Read-only'), 'read-only protocol');
    GlobalData.DataBase.ProtocolStudies(iProtocol).AnalysisStudy.Name = comment;
    db_save(1);
end

% ===== FIRST CHECK OF A FILE =====
% Same date, other content: never checked before by this Brainstorm
sMat = load(ProtocolFile);
other = sMat;
other.ProtocolStudies.AnalysisStudy.Name = 'other content';
save(ProtocolFile, '-struct', 'other');
Check(~bst_web_sync('Saved', iProtocol, sMat), 'same date, other content');
db_save(1);
Check(isempty(bst_web_sync('GetNotSaved')), 'protocol saved after the check');

% ===== ONLY A PIPELINE CHANGED =====
Check(~bst_web_sync('IsDbChanged'), 'nothing changed');
GlobalData.Processes.Pipelines(1).Processes = 'changed alone';
Check(bst_web_sync('IsDbChanged'), 'pipeline changed');
db_save(1);
Check(~bst_web_sync('IsDbChanged'), 'pipeline saved');
% Protocol detached or renamed: no protocol is modified
db = GlobalData.DataBase;
GlobalData.DataBase.ProtocolInfo(end).Comment = 'Other name';
Check(bst_web_sync('IsDbChanged'), 'protocol renamed');
GlobalData.DataBase.ProtocolInfo = GlobalData.DataBase.ProtocolInfo([]);
Check(bst_web_sync('IsDbChanged'), 'last protocol detached');
GlobalData.DataBase = db;
Check(~bst_web_sync('IsDbChanged'), 'same protocols');

% ===== PROTOCOL RENAMED IN THE OTHER WINDOW =====
name  = GlobalData.DataBase.ProtocolInfo(1).Comment;
other = load(DbFile);
other.ProtocolsListInfo(1).Comment = 'Renamed in the other window';
Write(DbFile, other);
GlobalData.Processes.Pipelines(1).Processes = 'changed here';
db_save(1);
saved = load(DbFile);
Check(strcmp(saved.ProtocolsListInfo(1).Comment, 'Renamed in the other window') && strcmp(GlobalData.DataBase.ProtocolInfo(1).Comment, 'Renamed in the other window'), 'protocol renamed in the other window');
% Renamed in the two windows: the name of this one stays
other = saved;
other.ProtocolsListInfo(1).Comment = 'Other name again';
Write(DbFile, other);
GlobalData.DataBase.ProtocolInfo(1).Comment = name;
db_save(1);
saved = load(DbFile);
Check(strcmp(saved.ProtocolsListInfo(1).Comment, name), 'protocol renamed in the two windows');

% ===== REGISTRATION OF THE DESKTOP VERSION =====
% The web version never changes this value: the one that the other window saved stays in the file
other = load(DbFile);
lock  = other.CloneLock;
other.CloneLock = 'value of the other window';
Write(DbFile, other);
for i = 1:2
    GlobalData.Processes.Pipelines(1).Processes = sprintf('save %d', i);
    db_save(1);
    saved = load(DbFile);
    Check(isequal(saved.CloneLock, 'value of the other window'), sprintf('registration of the other window, save %d', i));
end
other = load(DbFile);
other.CloneLock = lock;
Write(DbFile, other);
db_save(1);

% ===== LAST SAVE BEFORE CLOSING =====
GlobalData.DataBase.isProtocolModified(iProtocol) = 1;
bst_web_sync('Final', 1);
Check(bst_web_sync('IsConflict', iProtocol), 'a file that is correct is not written again');
GlobalData.DataBase.ProtocolStudies(iProtocol).AnalysisStudy.Name = 'changed during the closing';
Check(~bst_web_sync('IsConflict', iProtocol), 'a new change is written');
bst_web_sync('Final', 0);
db_save(1);
% The preferences were not written: they are written again after bst_exit.m
saved = load(DbFile);
BstMat = saved;
BstMat.Pipelines(1).Processes = 'written after the exit';
bst_web_sync('Merged', BstMat);
bst_web_sync('CheckExit');
saved2 = load(DbFile);
Check(isequal(saved2.Pipelines(1).Processes, 'written after the exit'), 'preferences written after the exit');
GlobalData.Processes.Pipelines(1).Processes = 'written after the exit';
db_save(1);

% ===== PROTOCOL THAT WAS READ-ONLY, NEXT START =====
sStudies = GlobalData.DataBase.ProtocolStudies(iProtocol);
SetWritable(ProtocolFile, 0);
GlobalData.DataBase.ProtocolStudies(iProtocol).AnalysisStudy.Name = 'Only in brainstorm.mat';
GlobalData.DataBase.isProtocolModified(iProtocol) = 1;
pause(1.1);
db_save(1);
SetWritable(ProtocolFile, 1);
% Same as bst_startup.m: the copy is read, without modification
bst_web_sync('ReadRecovery');
GlobalData.DataBase.isProtocolModified(iProtocol) = 0;
bst_web_sync('Update');
bst_web_sync('Recover');
Check(GlobalData.DataBase.isProtocolModified(iProtocol) && ~bst_web_sync('IsConflict', iProtocol), 'the copy must still be saved');
db_save(1);
sMat = load(ProtocolFile);
Check(strcmp(sMat.ProtocolStudies.AnalysisStudy.Name, 'Only in brainstorm.mat'), 'the copy is saved in the folder of the protocol');
% Only an option of the protocol changed
old = GlobalData.DataBase.ProtocolInfo(iProtocol).UseDefaultChannel;
SetWritable(ProtocolFile, 0);
GlobalData.DataBase.ProtocolInfo(iProtocol).UseDefaultChannel = 2 - old;
GlobalData.DataBase.isProtocolModified(iProtocol) = 1;
db_save(1);
SetWritable(ProtocolFile, 1);
bst_web_sync('ReadRecovery');
GlobalData.DataBase.isProtocolModified(iProtocol) = 0;
bst_web_sync('Recover');
Check(GlobalData.DataBase.isProtocolModified(iProtocol), 'the option of the protocol must still be saved');
GlobalData.DataBase.ProtocolInfo(iProtocol).UseDefaultChannel = old;
db_save(1);
sMat = load(ProtocolFile);
% The file was written later by somebody else: question
db_save(1);
SetWritable(ProtocolFile, 0);
GlobalData.DataBase.ProtocolStudies(iProtocol).AnalysisStudy.Name = 'Old copy';
db_save(1);
SetWritable(ProtocolFile, 1);
bst_web_sync('ReadRecovery');
pause(1.1);
save(ProtocolFile, '-struct', 'sMat');
bst_web_sync('Recover');
Check(bst_web_sync('IsConflict', iProtocol), 'newer file: the user decides');
% The other Brainstorm saves the file BEFORE the last save of the preferences here, then this MATLAB stops without closing
save(ProtocolFile, '-struct', 'sMat');
GlobalData.DataBase.ProtocolStudies(iProtocol) = sStudies;
bst_web_sync('Saved', iProtocol, sMat);
SetWritable(ProtocolFile, 0);
GlobalData.DataBase.ProtocolStudies(iProtocol).AnalysisStudy.Name = 'Old copy';
GlobalData.DataBase.isProtocolModified(iProtocol) = 1;
db_save(1);
pause(1.1);
SetWritable(ProtocolFile, 1);
sMat.ProtocolStudies.AnalysisStudy.Name = 'Work of the other window';
save(ProtocolFile, '-struct', 'sMat');
SetWritable(ProtocolFile, 0);
pause(1.1);
GlobalData.Processes.Pipelines(1).Processes = 'saved after the other window';
db_save(1);
SetWritable(ProtocolFile, 1);
% Second time: the desktop version saved the preferences, the version of the file is not known
desktop = rmfield(load(DbFile), 'ProtocolsListFiles');
for i = 1:2
    if (i == 2)
        Write(DbFile, desktop);
    end
    % Same as a new start: the file is read for the first time
    bst_web_sync('ReadRecovery');
    GlobalData.DataBase.isProtocolLoaded(iProtocol) = 0;
    bst_web_sync('Update');
    GlobalData.DataBase.isProtocolLoaded(iProtocol) = 1;
    GlobalData.DataBase.isProtocolModified(iProtocol) = 0;
    bst_web_sync('Update');
    bst_web_sync('Recover');
    Check(bst_web_sync('IsConflict', iProtocol), sprintf('file saved by the other window before the last save of the preferences: the user decides (%d)', i));
    db_save(1);
    saved = load(ProtocolFile);
    Check(strcmp(saved.ProtocolStudies.AnalysisStudy.Name, 'Work of the other window'), 'the work of the other window is not replaced');
end
GlobalData.DataBase.ProtocolStudies(iProtocol) = sStudies;
disp('test_sync: OK');
end


function s = Pipeline(name, content)
    s = struct('Name', name, 'Processes', content);
end


function s = Rename(s, name)
    s.Name = name;
end

% As the other Brainstorm: the date of the file has to be different
function Write(DbFile, sMat)
    pause(1.1);
    save(DbFile, '-struct', 'sMat');
end

function SetWritable(fileName, isWritable)
    if ~isWritable
        fileattrib(fileName, '-w');
    elseif ispc
        fileattrib(fileName, '+w');
    else
        fileattrib(fileName, '+w', 'u');
    end
end

function Check(isOk, name)
    if ~isOk
        error(['Not correct: ' name]);
    end
end
