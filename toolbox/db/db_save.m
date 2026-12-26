function isSaved = db_save(isIgnoreTime)
% DB_SAVE: Save Brainstorm database.
%
% USAGE:  isSaved = db_save(isIgnoreTime=0)
%
% OUTPUT:
%    - isSaved : 0 if at least one file could not be written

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
% Authors: Francois Tadel, 2008-2016

global GlobalData;
% Parse inputs
if (nargin < 1) || isempty(isIgnoreTime)
    isIgnoreTime = 0;
end

isSaved = 1;

% ===== CHECK LAST SAVE =====
% Calculate number of seconds since the last save
elapsed = toc(GlobalData.DataBase.LastSavedTime);
% If we are not required to save the database: return
if ~isIgnoreTime && (elapsed < 10 * 60)
    % disp('BST> Saving ignored.');
    return;
end

% ===== PREPARE BRAINSTORM.MAT =====
% Open progress bar
isProgress = bst_progress('isVisible');
bst_progress('start', 'Database auto-save', 'Saving database...');
% Compatibilty with previous of Brainstorm  (Added 04-June-2013)
if ~isfield(GlobalData.DataBase, 'isProtocolLoaded') || isempty(GlobalData.DataBase.isProtocolLoaded)
    GlobalData.DataBase.isProtocolLoaded = ones(1, length(GlobalData.DataBase.ProtocolInfo));
end
% Brainstorm information stored in root appdata to a 'brainstorm.mat' matrix
BstMat.iProtocol             = GlobalData.DataBase.iProtocol;
BstMat.ProtocolsListInfo     = GlobalData.DataBase.ProtocolInfo;
BstMat.ProtocolsListSubjects = GlobalData.DataBase.ProtocolSubjects;
BstMat.ProtocolsListStudies  = GlobalData.DataBase.ProtocolStudies;
BstMat.isProtocolLoaded      = GlobalData.DataBase.isProtocolLoaded;
BstMat.isProtocolModified    = GlobalData.DataBase.isProtocolModified;
BstMat.BrainStormDbDir       = GlobalData.DataBase.BrainstormDbDir;
BstMat.DbVersion             = GlobalData.DataBase.DbVersion;
BstMat.CloneLock             = GlobalData.Program.CloneLock;
BstMat.Colormaps             = GlobalData.Colormaps;
BstMat.ChannelMontages       = GlobalData.ChannelMontages;
BstMat.DataViewer.DefaultFactor = [];
BstMat.Pipelines   = GlobalData.Processes.Pipelines;
BstMat.Preferences = GlobalData.Preferences;
BstMat.Searches    = GlobalData.DataBase.Searches.All;
BstMat.Preferences.TopoLayoutOptions.TimeWindow = [];

% ===== SAVING PROTOCOLS =====
% Save each protocol structure in its data folder
for iProtocol = 1:length(GlobalData.DataBase.ProtocolInfo)
    % Protocol is not loaded: skip
    if ~GlobalData.DataBase.isProtocolLoaded(iProtocol)
        continue;
    end
    % Protocol matrix filename
    ProtocolFile = bst_fullfile(GlobalData.DataBase.ProtocolInfo(iProtocol).STUDIES, 'protocol.mat');
    % If file cannot be saved (protocol read-only): skip
    if ~file_attrib(ProtocolFile, 'w')
        if GlobalData.DataBase.isProtocolModified(iProtocol)
            db_protocol_version('Pending', iProtocol);
        end
        continue;
    end
    % Protocol is not modified: skip
    if ~GlobalData.DataBase.isProtocolModified(iProtocol)
        % Remove from the central database definition
        BstMat.ProtocolsListSubjects(iProtocol) = db_template('ProtocolSubjects');
        BstMat.ProtocolsListStudies(iProtocol)  = db_template('ProtocolStudies');
        BstMat.isProtocolLoaded(iProtocol)      = 0;
        continue;
    end
    % Changes of a previous session, and another Brainstorm saved this protocol: do not replace its version
    if db_protocol_version('IsChanged', iProtocol)
        disp(['BST> Warning: Protocol "' GlobalData.DataBase.ProtocolInfo(iProtocol).Comment '" was saved by another Brainstorm. Your changes are kept in your user folder.' 10 ...
              'BST> To read all the files again: right-click on the protocol > Reload. Or start Brainstorm again to use the other version.']);
        continue;
    end
    % Create protocol matrix
    ProtocolMat.ProtocolInfo      = GlobalData.DataBase.ProtocolInfo(iProtocol);
    ProtocolMat.ProtocolSubjects  = GlobalData.DataBase.ProtocolSubjects(iProtocol);
    ProtocolMat.ProtocolStudies   = GlobalData.DataBase.ProtocolStudies(iProtocol);
    ProtocolMat.DbVersion         = GlobalData.DataBase.DbVersion;
    ProtocolMat.LastAccessDate    = datestr(now);
    ProtocolMat.LastAccessUserDir = bst_get('UserDir');
    % Unique identifier of this version: two saves can have the same date
    [tmp, ProtocolMat.SaveId] = fileparts(tempname);
    % Remove useless fields
    ProtocolMat.ProtocolInfo = rmfield(ProtocolMat.ProtocolInfo, 'STUDIES');
    ProtocolMat.ProtocolInfo = rmfield(ProtocolMat.ProtocolInfo, 'SUBJECTS');
    % Display saving message
    disp(['BST> Saving protocol "' ProtocolMat.ProtocolInfo.Comment '"...']);

    % Save the protocol file
    try
        bst_save(ProtocolFile, ProtocolMat, 'v7');
    catch
        % The protocol stays loaded and modified, and a copy is saved in brainstorm.mat (as for the read-only protocols)
        disp(['BST> Error: Cannot save file "' ProtocolFile '".']);
        db_protocol_version('Pending', iProtocol);
        isSaved = 0;
        continue;
    end
    db_protocol_version('Set', iProtocol);
    % Remove from the central database definition
    BstMat.ProtocolsListSubjects(iProtocol) = db_template('ProtocolSubjects');
    BstMat.ProtocolsListStudies(iProtocol)  = db_template('ProtocolStudies');
    BstMat.isProtocolLoaded(iProtocol)      = 0;
    BstMat.isProtocolModified(iProtocol)    = 0;
    % Unload all the protocols that are not currently used
    if (iProtocol ~= GlobalData.DataBase.iProtocol)
        GlobalData.DataBase.ProtocolSubjects(iProtocol) = db_template('ProtocolSubjects');
        GlobalData.DataBase.ProtocolStudies(iProtocol)  = db_template('ProtocolStudies');
        GlobalData.DataBase.isProtocolLoaded(iProtocol) = 0;
    end
end


% ===== SAVE BRAINSTORM.MAT =====
%disp('BST> Saving user preferences...');
% Versions of the protocol files, to detect the changes of another Brainstorm at the next startup
if isfield(GlobalData.DataBase, 'ProtocolVersions')
    BstMat.ProtocolVersions = GlobalData.DataBase.ProtocolVersions;
end
% Get brainstorm database filename
BrainstormDbFile = bst_get('BrainstormDbFile');
% Save file
try
    bst_save(BrainstormDbFile, BstMat, 'v7');
catch err
    % Without interface: nobody can answer
    if ~bst_get('isGUI')
        rethrow(err);
    end
    disp(['BST> Error: Cannot save file "' BrainstormDbFile '".']);
    isSaved = 0;
end
% Record current time (also after an error: do not ask the same question after each action of the user)
GlobalData.DataBase.LastSavedTime = tic();
% Close progress bar
if ~isProgress
    bst_progress('stop');
end

