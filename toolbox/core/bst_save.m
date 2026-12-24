function bst_save(FileName, FileMat, Version, isAppend)
% BST_SAVE: Safe call to Matlab save() that adapts the format to the data.
%
% USAGE:  bst_save(FileName, FileMat, Version='v7', isAppend=0)
%
% INPUTS: 
%    - FileName : Full path to the file to save
%    - FileMat  : Structure to save in the file
%    - Version  : 'v6', fastest option, bigger files, no files >2Gb
%                 'v7', slower option, compressed, no files >2Gb
%                 'v7.3', much slower, compressed, allows files >2Gb
%    - isAppend : {0,1}, if 1 appends/overwrite the new specified fields to the file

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
% Authors: Francois Tadel, 2013-2023

% Parse inputs
if (nargin < 4) || isempty(isAppend)
    isAppend = 0;
end
if (nargin < 3) || isempty(Version)
    Version = 'v7';
else
    Version(Version == '-') = [];
end
    
% Check file size (>2Gb requires v7.3)
if ~strcmpi(Version, 'v7.3')
    s = whos('FileMat');
    sizeFile = s.bytes / 1024/1024/1024;
    if (sizeFile >= 2)
        disp(sprintf('BST> Warning: Uncompressed file size is %1.3f Gb, saving using v7.3 format...', sizeFile));
        Version = 'v7.3';
    end
end
% Check if all the mat-files should be compressed
if strcmpi(Version, 'v6') && bst_get('ForceMatCompression')
    Version = 'v7';
end

% Database files: keep a copy of the previous version until the new one is completely written
% (a write operation that fails destroys the existing file)
[fPath, fBase, fExt] = bst_fileparts(FileName);
isDbFile = ismember(fBase, {'brainstorm', 'protocol'}) && ~isAppend;
BackupFile = [];

% Save file
isStop = 0;
isSetFormat = 1;
while ~isStop
    % Try to save the file
    try
        if isDbFile && isempty(BackupFile) && (exist(FileName, 'file') == 2)
            BackupFile = CreateBackup(FileName);
        end
        if isAppend
            save(FileName, '-struct', 'FileMat', '-append');
        elseif isSetFormat
            % No idea why this is crashing randomly on some linux computers for some specific filenames...
            save(FileName, '-struct', 'FileMat', ['-' Version]);
        else
            save(FileName, '-struct', 'FileMat');
        end
        isStop = 1;
    % If file could not be saved
    catch
        % Database files: put the previous version back
        if ~isempty(BackupFile)
            isRestored = RestoreBackup(BackupFile, FileName);
            if isRestored
                BackupFile = [];
            end
        end
        % Try again without specifying the file format
        if ~isAppend && isSetFormat
            isSetFormat = 0;
            continue;
        end
        if isAppend && exist(FileName, 'file') ~= 2
            errorStr = 'Trying to append to inexistent file.';
        else
            errorStr = 'Disk full, disconnected or read-only.';
        end
        % Display error message
        disp(['BST> Error: Could not write file: ' FileName 10 ...
              'BST> ' errorStr]);
        % Display error message if possible
        if bst_get('isGUI') && ismember(fBase, {'brainstorm', 'protocol'})
            % Database file could not be written: ask user what to do
            res = java_dialog('question', [...
                'Error: ' errorStr 10 10 ...
                'Could not write file: ' 10 FileName 10], ...
                'Save file', [], {'Retry', 'Cancel'}, 'Retry');
            % Stop trying: the calling function must know that nothing was saved
            if ~isequal(res, 'Retry')
                error(['File was not saved: ' FileName 10 errorStr]);
            end
            isSetFormat = 1;
        else
            error(['Could not save file: ' FileName 10 errorStr]);
        end
    end
end

% Delete the copy of the previous version
if ~isempty(BackupFile) && (exist(BackupFile, 'file') == 2)
    delete(BackupFile);
end
end


%% ===== CREATE BACKUP =====
function BackupFile = CreateBackup(FileName)
    [fPath, fBase, fExt] = bst_fileparts(FileName);
    [tmp, uniqueTag] = bst_fileparts(tempname);
    % In the same folder, or in the temporary folder if it is not possible to create new files there
    BackupFile = bst_fullfile(fPath, [fBase '_backup_' uniqueTag fExt]);
    isOk = copyfile(FileName, BackupFile, 'f');
    if ~isOk
        DeleteFile(BackupFile);
        BackupFile = bst_fullfile(bst_get('BrainstormTmpDir'), [fBase '_backup_' uniqueTag fExt]);
        isOk = copyfile(FileName, BackupFile, 'f');
    end
    % No copy: do not take the risk of destroying the existing file
    if ~isOk
        DeleteFile(BackupFile);
        error('Cannot create a copy of the existing file.');
    end
end


%% ===== RESTORE BACKUP =====
function isOk = RestoreBackup(BackupFile, FileName)
    % Copy first, to keep the permissions and the links of the original file
    isOk = copyfile(BackupFile, FileName, 'f') && isequal(GetFileSize(BackupFile), GetFileSize(FileName));
    if isOk
        DeleteFile(BackupFile);
    % Disk full: moving a file in the same folder does not need more space
    else
        isOk = movefile(BackupFile, FileName, 'f');
    end
    if ~isOk
        disp(['BST> The previous version of the file is available here: ' BackupFile]);
    end
end

function s = GetFileSize(FileName)
    d = dir(FileName);
    s = [d.bytes];
end

function DeleteFile(FileName)
    if (exist(FileName, 'file') == 2)
        delete(FileName);
    end
end
