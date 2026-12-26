function res = db_protocol_version(action, iProtocol, Version)
% DB_PROTOCOL_VERSION: Identify the version of protocol.mat on which the list of files in memory is based.
%
% USAGE:            db_protocol_version('Set', iProtocol)       : The list in memory is the same as protocol.mat
%                   db_protocol_version('Set', iProtocol, Version) : The list in memory replaces this version of protocol.mat
%         Version = db_protocol_version('Read', iProtocol)      : Current version of protocol.mat
%                   db_protocol_version('Pending', iProtocol)   : The changes could not be saved: check the version before the next try
%       isChanged = db_protocol_version('IsChanged', iProtocol) : 1 if the list has changes that wait (or comes from a previous session),
%                                                                 and protocol.mat was saved by another Brainstorm since then
%                   db_protocol_version('Move', iProtocol, OldStudies) : The folder of the protocol changed: keep the known version,
%                                                                 and check it before the next save
%       BackupFile = db_protocol_version('Backup', iProtocol)   : Save the list of files in memory in the user folder (empty if it fails)
%                   db_protocol_version('Startup')              : Check the protocols saved in brainstorm.mat
%
% DESCRIPTION:
%     The version is written in protocol.mat (unique name, date and user folder of the last save) and does not depend on the
%     dates of the files, which can be wrong on shared folders.
%     Versions are identified by the name of the file, and saved in brainstorm.mat.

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
res = [];
if ~isfield(GlobalData.DataBase, 'ProtocolVersions') || isempty(GlobalData.DataBase.ProtocolVersions)
    GlobalData.DataBase.ProtocolVersions = repmat(struct('File', '', 'Version', '', 'isCheck', 0), 0);
end

switch (action)
    case 'Set'
        ProtocolFile = GetFile(iProtocol);
        iVer = find(strcmp({GlobalData.DataBase.ProtocolVersions.File}, ProtocolFile), 1);
        if isempty(iVer)
            iVer = length(GlobalData.DataBase.ProtocolVersions) + 1;
        end
        GlobalData.DataBase.ProtocolVersions(iVer).File    = ProtocolFile;
        if (nargin < 3)
            Version = ReadVersion(ProtocolFile);
        end
        GlobalData.DataBase.ProtocolVersions(iVer).Version = Version;
        GlobalData.DataBase.ProtocolVersions(iVer).isCheck = 0;

    case 'Read'
        res = ReadVersion(GetFile(iProtocol));

    case 'Pending'
        SetPending(GetFile(iProtocol));

    case 'IsChanged'
        ProtocolFile = GetFile(iProtocol);
        iVer = find(strcmp({GlobalData.DataBase.ProtocolVersions.File}, ProtocolFile), 1);
        res = ~isempty(iVer) && isequal(GlobalData.DataBase.ProtocolVersions(iVer).isCheck, 1) && file_exist(ProtocolFile) && ...
              ~strcmp(GlobalData.DataBase.ProtocolVersions(iVer).Version, ReadVersion(ProtocolFile));

    case 'Move'
        % Third input: previous folder STUDIES
        OldFile = bst_fullfile(Version, 'protocol.mat');
        ProtocolFile = GetFile(iProtocol);
        iVer = find(strcmp({GlobalData.DataBase.ProtocolVersions.File}, OldFile), 1);
        if isempty(iVer) || strcmp(OldFile, ProtocolFile)
            return;
        end
        GlobalData.DataBase.ProtocolVersions(iVer).File    = ProtocolFile;
        GlobalData.DataBase.ProtocolVersions(iVer).isCheck = 1;
        % Remove the version of a previous protocol in the same folder
        iOther = setdiff(find(strcmp({GlobalData.DataBase.ProtocolVersions.File}, ProtocolFile)), iVer);
        GlobalData.DataBase.ProtocolVersions(iOther) = [];

    case 'Backup'
        % Same contents as protocol.mat
        ProtocolMat.ProtocolInfo     = GlobalData.DataBase.ProtocolInfo(iProtocol);
        ProtocolMat.ProtocolSubjects = GlobalData.DataBase.ProtocolSubjects(iProtocol);
        ProtocolMat.ProtocolStudies  = GlobalData.DataBase.ProtocolStudies(iProtocol);
        ProtocolMat.DbVersion        = GlobalData.DataBase.DbVersion;
        c = clock();
        res = bst_fullfile(bst_get('BrainstormUserDir'), sprintf('protocol_%s_%04d%02d%02d_%02d%02d%02d.mat', file_standardize(ProtocolMat.ProtocolInfo.Comment), fix(c)));
        res = file_unique(res);
        try
            bst_save(res, ProtocolMat, 'v7');
        catch
            res = [];
        end

    case 'Startup'
        % Versions of previous sessions: protocol.mat can be saved by another Brainstorm at any time
        for iVer = 1:length(GlobalData.DataBase.ProtocolVersions)
            GlobalData.DataBase.ProtocolVersions(iVer).isCheck = 1;
        end
        for iProtocol = find(GlobalData.DataBase.isProtocolLoaded(:)')
            ProtocolFile = GetFile(iProtocol);
            isModified = GlobalData.DataBase.isProtocolModified(iProtocol);
            isKnown = any(strcmp({GlobalData.DataBase.ProtocolVersions.File}, ProtocolFile));
            % Changes without any known version: never replace a file that comes back later
            if isModified && ~isKnown
                SetPending(ProtocolFile);
            end
            % Nothing to compare: file not available, or no change and no version (brainstorm.mat of an older Brainstorm)
            if ~file_exist(ProtocolFile) || (~isModified && ~isKnown)
                continue;
            end
            % Same version: the changes are saved at the next save
            if isKnown && ~db_protocol_version('IsChanged', iProtocol)
                continue;
            end
            % Other version: keep a copy of the changes, and use protocol.mat
            if isModified
                BackupFile = db_protocol_version('Backup', iProtocol);
                Comment = GlobalData.DataBase.ProtocolInfo(iProtocol).Comment;
                if isempty(BackupFile)
                    disp(['BST> Warning: Protocol "' Comment '" was saved by another Brainstorm. Your changes of the list of files are not saved.']);
                    continue;
                end
                disp(['BST> Warning: Protocol "' Comment '" was saved by another Brainstorm. The version of this other Brainstorm is used.' 10 ...
                      'BST> Your list of files was saved in: ' BackupFile 10 ...
                      'BST> If files are missing in the database explorer: right-click on the protocol > Reload.']);
            end
            GlobalData.DataBase.ProtocolSubjects(iProtocol)   = db_template('ProtocolSubjects');
            GlobalData.DataBase.ProtocolStudies(iProtocol)    = db_template('ProtocolStudies');
            GlobalData.DataBase.isProtocolLoaded(iProtocol)   = 0;
            GlobalData.DataBase.isProtocolModified(iProtocol) = 0;
        end
end
end


%% ===== GET FILE =====
function ProtocolFile = GetFile(iProtocol)
    global GlobalData;
    ProtocolFile = bst_fullfile(GlobalData.DataBase.ProtocolInfo(iProtocol).STUDIES, 'protocol.mat');
end


%% ===== SET PENDING =====
% Unknown version ('?'): different from any file
function SetPending(ProtocolFile)
    global GlobalData;
    iVer = find(strcmp({GlobalData.DataBase.ProtocolVersions.File}, ProtocolFile), 1);
    if isempty(iVer)
        iVer = length(GlobalData.DataBase.ProtocolVersions) + 1;
        GlobalData.DataBase.ProtocolVersions(iVer).File    = ProtocolFile;
        GlobalData.DataBase.ProtocolVersions(iVer).Version = '?';
    end
    GlobalData.DataBase.ProtocolVersions(iVer).isCheck = 1;
end


%% ===== READ VERSION =====
% Empty if the file does not exist or cannot be read
function Version = ReadVersion(ProtocolFile)
    Version = '';
    if ~file_exist(ProtocolFile)
        return;
    end
    warnState = warning('off', 'MATLAB:load:variableNotFound');
    try
        FileMat = load(ProtocolFile, 'SaveId', 'LastAccessDate', 'LastAccessUserDir');
        dirFile = dir(ProtocolFile);
        Version = sprintf('%d', dirFile(1).bytes);
        if isfield(FileMat, 'SaveId')
            Version = [Version, '|', FileMat.SaveId];
        end
        if isfield(FileMat, 'LastAccessDate')
            Version = [Version, '|', FileMat.LastAccessDate];
        end
        if isfield(FileMat, 'LastAccessUserDir')
            Version = [Version, '|', FileMat.LastAccessUserDir];
        end
    catch
        Version = '';
    end
    warning(warnState);
end
