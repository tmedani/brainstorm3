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

function Check(isOk, name)
    if ~isOk
        error(['Not correct: ' name]);
    end
end
