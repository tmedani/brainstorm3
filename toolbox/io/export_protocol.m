function export_protocol(iProtocol, iSubjects, OutputFile)
% EXPORT_PROTOCOL: Export a protocol into a zip file.
% 
% USAGE:  export_protocol(iProtocol, iSubjects, OutputFile)
%         export_protocol(iProtocol, iSubjects)        : Ask for the output filename
%         export_protocol(iProtocol)                   : Export all the subjects of protocol, ask for the output filename
%         export_protocol()                            : Export current protocol, ask for the output filename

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
% Authors: Francois Tadel, 2012-2015
%          Martin Cousineau, 2019
%          Raymundo Cassani, 2026

global GlobalData;

%% ===== PARSE INPUTS =====
if (nargin < 3)
    OutputFile = [];
end
if (nargin < 2)
    iSubjects = [];
end
if (nargin < 1) || isempty(iProtocol)
    iProtocol = bst_get('iProtocol');
else
    gui_brainstorm('SetCurrentProtocol', iProtocol);
end
% Check protocol indice
if isempty(iProtocol) || (iProtocol == 0)
    bst_error('Invalid protocol indice.', 'Export protocol', 0); 
    return
end
% Get protocol description
ProtocolInfo = bst_get('ProtocolInfo');
% Get output filename
if isempty(OutputFile)
    % Get default directories
    LastUsedDirs = bst_get('LastUsedDirs');
	% Default output filename
    if isempty(iSubjects)
        OutputFile = bst_fullfile(LastUsedDirs.ExportProtocol, file_standardize([ProtocolInfo.Comment, '.zip']));
    elseif length(iSubjects) == 1
        sSubject = bst_get('Subject', iSubjects);
        OutputFile = bst_fullfile(LastUsedDirs.ExportProtocol, file_standardize([ProtocolInfo.Comment, '_', sSubject.Name, '.zip']));
    else
        OutputFile = bst_fullfile(LastUsedDirs.ExportProtocol, file_standardize([ProtocolInfo.Comment, '_', num2str(length(iSubjects)), '_Subjects', '.zip']));
    end
    % File selection
    OutputFile = java_getfile('save', 'Export protocol', OutputFile, 'single', 'files', ...
                              {{'.zip'}, 'Zip files (*.zip)', 'ZIP'}, 1);
    if isempty(OutputFile)
        return
    end
    % Save new default export path
    LastUsedDirs.ExportProtocol = bst_fileparts(OutputFile);
    bst_set('LastUsedDirs', LastUsedDirs);
end
% Force saving database
db_save(1);


%% ===== ZIP FILES =====
% Progress bar
bst_progress('start', 'Export protocol', 'Creating zip file...');
% Cd to protocol folder
prevFolder = pwd;
cd(bst_fileparts(ProtocolInfo.SUBJECTS, 1));
% Prefixes to add to the folders
[tmp__, anatFolder] = bst_fileparts(ProtocolInfo.SUBJECTS, 1);
[tmp__, dataFolder] = bst_fileparts(ProtocolInfo.STUDIES, 1);
% Build list of files to zip
if isempty(iSubjects)
    % Add the entire subject folder
    ListZip = {anatFolder};
    % List files in studies: add all files
    allFiles = dir(ProtocolInfo.STUDIES);
    for i = 1:length(allFiles)
        if (allFiles(i).name(1) ~= '.')
            ListZip{end+1} = bst_fullfile(dataFolder, allFiles(i).name);
        end
    end
else
    % Create a temporary protocol.mat for future database update information
    ProtocolMat = struct();
    ProtocolMat.ProtocolInfo      = GlobalData.DataBase.ProtocolInfo(iProtocol);
    ProtocolMat.ProtocolSubjects  = GlobalData.DataBase.ProtocolSubjects(iProtocol);
    ProtocolMat.ProtocolStudies   = GlobalData.DataBase.ProtocolStudies(iProtocol);
    ProtocolMat.DbVersion         = GlobalData.DataBase.DbVersion;
    ProtocolMat.LastAccessDate    = datestr(now);
    ProtocolMat.LastAccessUserDir = bst_get('UserDir');
    % Remove useless fields
    StudyDir = ProtocolMat.ProtocolInfo.STUDIES;
    ProtocolMat.ProtocolInfo = rmfield(ProtocolMat.ProtocolInfo, 'STUDIES');
    ProtocolMat.ProtocolInfo = rmfield(ProtocolMat.ProtocolInfo, 'SUBJECTS');
    % List files for Default Subject, Default Study and Inter Study
    ListZip = {bst_fullfile(anatFolder, bst_get('DirDefaultSubject')), ...
               bst_fullfile(dataFolder, bst_get('DirDefaultStudy')),   ...
               bst_fullfile(dataFolder, bst_get('DirAnalysisInter'))};
    % Aggregate iStudies for selected Subjects
    iStudies = [];
    for ix = 1 : length(iSubjects)
        % Get default study for this subject
        sSubject = bst_get('Subject', iSubjects(ix), 1);
        sStudy   = bst_get('AnalysisIntraStudy', iSubjects(ix));
        % Studies for this subject
        [~, iStudiesSub] = bst_get('StudyWithSubject', ProtocolMat.ProtocolSubjects.Subject(iSubjects(ix)).FileName, 'default_study', 'intra_subject');
        iStudies = [iStudies, iStudiesSub];
        % Add all files for this subject
        ListZip = [ListZip, ...
                   {bst_fullfile(anatFolder, bst_fileparts(sSubject.FileName)), ...
                    bst_fullfile(dataFolder, bst_fileparts(bst_fileparts(sStudy.FileName))), ...
                   }, ...
                  ];
    end
    % Keep required Subjects and their Studies
    ProtocolMat.ProtocolSubjects.Subject = ProtocolMat.ProtocolSubjects.Subject(iSubjects);
    ProtocolMat.ProtocolStudies.Study    = ProtocolMat.ProtocolStudies.Study(iStudies);
    ProtocolFile = bst_fullfile(dataFolder, 'protocol.mat');
    % Put aside the file of the protocol, and get it back at the end, also in case of error:
    % it is never written again from the list in memory, because it can be the version of another Brainstorm
    OrigFile = bst_fullfile(StudyDir, 'protocol.mat');
    if file_exist(OrigFile)
        BackupFile = file_unique(bst_fullfile(StudyDir, 'protocol_export_backup.mat'));
        % Stop here if it is not possible: the original file must not be replaced
        try
            isMoved = file_move(OrigFile, BackupFile);
        catch
            isMoved = 0;
        end
        if ~isMoved || file_exist(OrigFile) || ~file_exist(BackupFile)
            cd(prevFolder);
            bst_progress('stop');
            bst_error(['Cannot write in the folder of the protocol:' 10 StudyDir], 'Export protocol', 0);
            return
        end
    else
        BackupFile = [];
    end
    restoreObj = onCleanup(@()RestoreProtocolFile(OrigFile, BackupFile));
    bst_save(ProtocolFile, ProtocolMat, 'v7');
    ListZip = [ListZip, {ProtocolFile}];
end
% Zip
zip(OutputFile, ListZip);
% Restore protocol file
if ~isempty(iSubjects)
    clear restoreObj;
    % The original file is not back: the user must know where it is
    if ~isempty(BackupFile) && file_exist(BackupFile)
        cd(prevFolder);
        bst_progress('stop');
        bst_error(['The file protocol.mat could not be restored after the export.' 10 ...
                   'Please rename this file to "protocol.mat":' 10 BackupFile], 'Export protocol', 0);
        return
    end
    % There was no file before
    if isempty(BackupFile)
        GlobalData.DataBase.isProtocolModified(iProtocol) = 1;
        db_save(1);
    end
end
% Restore initial folder
cd(prevFolder);
% Close progress bar
bst_progress('stop');

end


%% ===== RESTORE PROTOCOL FILE =====
% If the original file cannot be restored, it stays in BackupFile
function RestoreProtocolFile(OrigFile, BackupFile)
    try
        if isempty(BackupFile)
            % There was no file before: remove the temporary protocol file
            if file_exist(OrigFile)
                file_delete(OrigFile, 1);
            end
        elseif file_exist(BackupFile)
            % Get back the original one, instead of the temporary protocol file
            file_move(BackupFile, OrigFile);
        end
    catch
        % Checked below
    end
    if ~isempty(BackupFile) && file_exist(BackupFile)
        disp(['BST> Error: Cannot restore the file "' OrigFile '".' 10 ...
              'BST> Please rename this file to "protocol.mat": ' BackupFile]);
    end
end
