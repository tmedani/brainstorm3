function varargout = process_channel_directional( varargin )
% PROCESS_CHANNEL_DIRECTIONAL: Add a directional depth electrode (contacts around the shaft) to a folder.
%
% USAGE:  OutputFiles = process_channel_directional('Run', sProcess, sInputs)
%
% DESCRIPTION:
%    The contacts are placed from a model file (.json or .mat, format described in channel_directional),
%    the position of the model origin (tip), a second point on the axis (entry), and the rotation of the
%    electrode around its axis (roll). Coordinates in millimeters, in the SCS coordinates of the subject.
%    - Angle 0 of the model points to the selected direction (anterior, left or superior), projected on
%      the plane normal to the axis. Choose a direction that is not along the electrode.
%    - The folder is created if needed. It must not contain recordings: add the electrodes first, then
%      import the recordings in the same folder.
%    - The subject must have one channel file per folder (not "one channel file for all the folders").
%    - The shaft surface is added to the anatomy of the subject, unless the subject uses the default anatomy.
%    - Errors and warnings are written in the process report.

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


%% ===== GET DESCRIPTION =====
function sProcess = GetDescription() %#ok<DEFNU>
    % Description the process
    sProcess.Comment     = 'Add directional depth electrode';
    sProcess.Category    = 'Custom';
    sProcess.SubGroup    = {'Import', 'Channel file'};
    sProcess.Index       = 38;
    sProcess.Description = '';
    % Definition of the input accepted by this process
    sProcess.InputTypes  = {'import'};
    sProcess.OutputTypes = {'import'};
    sProcess.nInputs     = 1;
    sProcess.nMinFiles   = 0;
    % Option: Subject name
    sProcess.options.subjectname.Comment = 'Subject name:';
    sProcess.options.subjectname.Type    = 'subjectname';
    sProcess.options.subjectname.Value   = '';
    % Option: Folder name
    sProcess.options.condition.Comment = 'Folder name (no recordings):';
    sProcess.options.condition.Type    = 'text';
    sProcess.options.condition.Value   = 'Implantation';
    % Option: Model file
    SelectOptions = {...
        '', ...                               % Filename
        '', ...                               % FileFormat
        'open', ...                           % Dialog type: {open,save}
        'Directional electrode model', ...    % Window title
        'ImportChannel', ...                  % LastUsedDir: {ImportData,ImportChannel,ImportAnat,ExportChannel,ExportData,ExportAnat,ExportProtocol,ExportImage,ExportScript}
        'single', ...                         % Selection mode: {single,multiple}
        'files', ...                          % Selection mode: {files,dirs,files_and_dirs}
        {{'.json', '.mat'}, 'Directional electrode model (*.json;*.mat)', 'DIRECTIONAL'}, ... % Available file formats
        ''};                                  % DefaultFormats: none (the selected format is not saved in the preferences)
    sProcess.options.modelfile.Comment = 'Electrode model file:';
    sProcess.options.modelfile.Type    = 'filename';
    sProcess.options.modelfile.Value   = SelectOptions;
    % Option: Electrode name
    sProcess.options.elecname.Comment = 'Electrode name:';
    sProcess.options.elecname.Type    = 'text';
    sProcess.options.elecname.Value   = 'A';
    % Option: Tip and entry
    sProcess.options.label1.Comment = '<BR>Position in millimeters, SCS coordinates (x,y,z):';
    sProcess.options.label1.Type    = 'label';
    sProcess.options.tip.Comment = 'Tip (model origin):';
    sProcess.options.tip.Type    = 'value';
    sProcess.options.tip.Value   = {[0 0 0], 'list', 2};
    sProcess.options.entry.Comment = 'Entry (other point on the axis):';
    sProcess.options.entry.Type    = 'value';
    sProcess.options.entry.Value   = {[0 0 0], 'list', 2};
    % Option: Orientation
    sProcess.options.label2.Comment = '<BR>Orientation around the axis (degrees, counterclockwise seen from the entry):';
    sProcess.options.label2.Type    = 'label';
    sProcess.options.refdir.Comment = 'Angle 0 towards: ';
    sProcess.options.refdir.Type    = 'combobox';
    sProcess.options.refdir.Value   = {1, {'Anterior (SCS +x)', 'Left (SCS +y)', 'Superior (SCS +z)'}};
    sProcess.options.roll.Comment = 'Rotation of the electrode (roll): ';
    sProcess.options.roll.Type    = 'value';
    sProcess.options.roll.Value   = {0, 'deg', 1};
    % Option: Shaft surface
    sProcess.options.addshaft.Comment = 'Add the shaft surface to the anatomy of the subject';
    sProcess.options.addshaft.Type    = 'checkbox';
    sProcess.options.addshaft.Value   = 1;
end


%% ===== FORMAT COMMENT =====
function Comment = FormatComment(sProcess) %#ok<DEFNU>
    Comment = [sProcess.Comment ': ' sProcess.options.elecname.Value];
end


%% ===== RUN =====
function OutputFiles = Run(sProcess, sInputs) %#ok<DEFNU>
    OutputFiles = {};
    % ===== OPTIONS =====
    % Subject
    SubjectName = file_standardize(sProcess.options.subjectname.Value);
    if isempty(SubjectName)
        bst_report('Error', sProcess, [], 'Subject name is empty.');
        return;
    end
    sSubject = bst_get('Subject', SubjectName);
    if isempty(sSubject)
        bst_report('Error', sProcess, [], ['Subject "' SubjectName '" does not exist.']);
        return;
    end
    if (sSubject.UseDefaultChannel ~= 0)
        bst_report('Error', sProcess, [], ['Subject "' SubjectName '" uses one channel file for all its folders: ' ...
            'directional electrodes need one channel file per folder (edit the subject properties).']);
        return;
    end
    % Folder
    Condition = file_standardize(sProcess.options.condition.Value);
    if isempty(Condition)
        bst_report('Error', sProcess, [], 'Folder name is empty.');
        return;
    end
    % Model file
    ModelFile = sProcess.options.modelfile.Value{1};
    if isempty(ModelFile)
        bst_report('Error', sProcess, [], 'Electrode model file is not selected.');
        return;
    end
    % Electrode name
    OPTIONS.ElecName = strtrim(sProcess.options.elecname.Value);
    if isempty(OPTIONS.ElecName)
        bst_report('Error', sProcess, [], 'Electrode name is empty.');
        return;
    end
    % Position and orientation
    Tip   = sProcess.options.tip.Value{1}(:) / 1000;
    Entry = sProcess.options.entry.Value{1}(:) / 1000;
    if (length(Tip) ~= 3) || (length(Entry) ~= 3)
        bst_report('Error', sProcess, [], 'Tip and entry must be three coordinates (x,y,z) in millimeters.');
        return;
    end
    Roll = sProcess.options.roll.Value{1};
    RefDirs = {[1;0;0], [0;1;0], [0;0;1]};
    OPTIONS.RefDir = RefDirs{sProcess.options.refdir.Value{1}};
    OPTIONS.AddShaft = sProcess.options.addshaft.Value;

    % ===== CHECK BEFORE CREATING THE FOLDER =====
    try
        sModel = channel_directional('ReadModel', ModelFile);
        channel_directional('PlaceContacts', sModel, Tip, Entry, Roll, OPTIONS);
        if OPTIONS.AddShaft && ~sSubject.UseDefaultAnat
            channel_directional('CreateShaft', sModel, Tip, Entry, OPTIONS);
        end
    catch e
        bst_report('Error', sProcess, [], e.message);
        return;
    end

    % ===== ADD ELECTRODE =====
    [sStudy, iStudy] = bst_get('StudyWithCondition', bst_fullfile(SubjectName, Condition));
    if isempty(sStudy)
        iStudy = db_add_condition(SubjectName, Condition, 1);
        if isempty(iStudy)
            bst_report('Error', sProcess, [], ['Cannot create folder "' Condition '".']);
            return;
        end
    end
    try
        [ChannelFile, ShaftFile, Info] = channel_directional('AddToStudy', iStudy, sModel, Tip, Entry, Roll, OPTIONS);
    catch e
        bst_report('Error', sProcess, [], e.message);
        return;
    end
    % Report
    for i = 1:length(Info.Warnings)
        bst_report('Warning', sProcess, [], Info.Warnings{i});
    end
    strInfo = sprintf('Electrode %s (%s, %d contacts) added to %s', OPTIONS.ElecName, sModel.Model, length(sModel.Contacts.Index), ChannelFile);
    if ~isempty(ShaftFile)
        strInfo = [strInfo 10 'Shaft surface: ' ShaftFile];
    end
    bst_report('Info', sProcess, [], strInfo);
    OutputFiles = {'import'};
end
