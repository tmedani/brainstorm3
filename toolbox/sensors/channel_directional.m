function varargout = channel_directional(varargin)
% CHANNEL_DIRECTIONAL: Directional depth electrodes: contacts placed around the shaft (e.g. DiSc arrays).
%
% USAGE:  sModel    = channel_directional('ReadModel', ModelFile)
%         sModel    = channel_directional('CheckModel', sModel)
%                     channel_directional('SaveModel', ModelFile, sModel)
%         sContacts = channel_directional('LayoutFromRules', ColumnAngles, ColumnFirstZ, Pitch, NPerColumn)
%
% DESCRIPTION:
%    The electrode models of the iEEG panel (panel_ieeg>GetElectrodeModels) are rows of ring contacts,
%    equally spaced along the axis. A directional electrode has contacts at different angles around the
%    shaft. Its model lists each contact with its angle and its axial position.
%
% FRAME OF THE MODEL:
%    - z axis: axis of the shaft. z = 0 (model origin) is the deep end of the cylindrical part of the shaft.
%    - With TipShape='cone', the cone is below the origin: its apex is at z = -TipLength.
%    - Angles: around the z axis, in degrees. Angle 0 is defined when the electrode is placed (see PlaceContacts).
%
% MODEL STRUCTURE (sModel, all distances in meters, angles in degrees):
%    Required:
%    - Model           : Name of the model
%    - ElecDiameter    : Diameter of the shaft
%    - ContactRadius   : Distance from the axis to the center of the contacts (can differ from ElecDiameter/2)
%    - ContactDiameter : Diameter of one contact (used for display)
%    - Contacts        : Structure with three vectors of the same length N:
%                        .Index     : Number of the contact, positive integer (channel name = <ElecName><Index>)
%                        .Angle_deg : Angle of the center of the contact around the axis
%                        .Z_m       : Axial position of the center of the contact (from the model origin)
%    Optional (default):
%    - Version ('')        : Version of the model
%    - Status ('')         : Free text, saved in the history of the channel file
%    - Type ('SEEG')       : Channel type, must be 'SEEG'
%    - ContactSpacing ([]) : Axial pitch, for display in the iEEG panel only
%    - ElecLength ([])     : Length of the shaft of the device, for information only (not used for the placement)
%    - TipShape ('flat')   : Shape of the tip: 'flat' or 'cone'
%    - TipLength (0)       : Length of the cone, if TipShape='cone'
%    Other fields are kept and ignored.
%
% MODEL FILES:
%    - .json: the structure above (bst_jsonencode / bst_jsondecode). Example (illustration only, not a real
%      device): 3 levels of 3 contacts at 0, 120 and 240 degrees, 2 mm apart:
%         {"Model": "Example-9", "ElecDiameter": 0.0013, "ContactRadius": 0.00065, "ContactDiameter": 0.001,
%          "Contacts": {"Index": [1,2,3,4,5,6,7,8,9],
%                       "Angle_deg": [0,120,240,0,120,240,0,120,240],
%                       "Z_m": [0.001,0.001,0.001,0.003,0.003,0.003,0.005,0.005,0.005]}}
%    - .mat : a variable named "Model" with the structure above
%    - LayoutFromRules writes the Contacts structure of a layout in columns.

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


%% ===== READ MODEL =====
% Read a model file (.json or .mat) and check its contents
function sModel = ReadModel(ModelFile)
    if ~file_exist(ModelFile)
        error(['Directional electrode model: file not found: ' ModelFile]);
    end
    [tmp, tmp, fExt] = bst_fileparts(ModelFile);
    switch lower(fExt)
        case '.json'
            sModel = bst_jsondecode(ModelFile);
        case '.mat'
            sMat = load(ModelFile);
            if ~isfield(sMat, 'Model')
                error(['Directional electrode model: no variable "Model" in file: ' ModelFile]);
            end
            sModel = sMat.Model;
        otherwise
            error(['Directional electrode model: unknown file extension "' fExt '" (expected .json or .mat).']);
    end
    try
        sModel = CheckModel(sModel);
    catch e
        error([e.message 10 'File: ' ModelFile]);
    end
end


%% ===== SAVE MODEL =====
% Save a model structure in a .json or .mat file
function SaveModel(ModelFile, sModel)
    sModel = CheckModel(sModel);
    [tmp, tmp, fExt] = bst_fileparts(ModelFile);
    switch lower(fExt)
        case '.json'
            fid = fopen(ModelFile, 'w');
            if (fid < 0)
                error(['Cannot write file: ' ModelFile]);
            end
            fwrite(fid, bst_jsonencode(sModel, 1));
            fclose(fid);
        case '.mat'
            Model = sModel; %#ok<NASGU>
            save(ModelFile, 'Model', '-v7');
        otherwise
            error(['Directional electrode model: unknown file extension "' fExt '" (expected .json or .mat).']);
    end
end


%% ===== CHECK MODEL =====
% Check the fields of a model and add the missing optional fields
function sModel = CheckModel(sModel)
    % Required fields
    if ~isstruct(sModel) || (numel(sModel) ~= 1)
        error('Directional electrode model: the model must be a structure.');
    end
    reqFields = {'Model', 'ElecDiameter', 'ContactRadius', 'ContactDiameter', 'Contacts'};
    isMissing = ~isfield(sModel, reqFields);
    if any(isMissing)
        error(['Directional electrode model: missing fields: ' sprintf('%s ', reqFields{isMissing})]);
    end
    if isempty(sModel.Model) || ~ischar(sModel.Model)
        error('Directional electrode model: field "Model" must contain the name of the model.');
    end
    % Optional fields: default values
    sDefault = struct('Version',        '', ...
                      'Status',         '', ...
                      'Type',           'SEEG', ...
                      'ContactSpacing', [], ...
                      'ElecLength',     [], ...
                      'TipShape',       'flat', ...
                      'TipLength',      0);
    defFields = fieldnames(sDefault);
    for i = 1:length(defFields)
        if ~isfield(sModel, defFields{i}) || (isempty(sModel.(defFields{i})) && ~isempty(sDefault.(defFields{i})))
            sModel.(defFields{i}) = sDefault.(defFields{i});
        end
    end
    % Channel type: directional contacts are on depth electrodes
    if ~ischar(sModel.Type) || ~strcmpi(sModel.Type, 'SEEG')
        error('Directional electrode model: field "Type" must be "SEEG".');
    end
    sModel.Type = 'SEEG';
    % Sizes: positive values
    sizeFields = {'ElecDiameter', 'ContactRadius', 'ContactDiameter'};
    for i = 1:length(sizeFields)
        if ~IsPositiveScalar(sModel.(sizeFields{i}))
            error(['Directional electrode model: field "' sizeFields{i} '" must be a positive value in meters.']);
        end
    end
    optFields = {'ElecLength', 'ContactSpacing'};
    for i = 1:length(optFields)
        if ~isempty(sModel.(optFields{i})) && ~IsPositiveScalar(sModel.(optFields{i}))
            error(['Directional electrode model: field "' optFields{i} '" must be empty or a positive value in meters.']);
        end
    end
    % Tip
    if ~ischar(sModel.TipShape) || ~ismember(lower(sModel.TipShape), {'flat', 'cone'})
        error('Directional electrode model: field "TipShape" must be "flat" or "cone".');
    end
    sModel.TipShape = lower(sModel.TipShape);
    if ~isnumeric(sModel.TipLength) || ~isscalar(sModel.TipLength) || ~isreal(sModel.TipLength) || ~isfinite(sModel.TipLength) || (sModel.TipLength < 0)
        error('Directional electrode model: field "TipLength" must be a value >= 0 in meters.');
    end
    % Table of contacts
    sContacts = sModel.Contacts;
    ctFields = {'Index', 'Angle_deg', 'Z_m'};
    if ~isstruct(sContacts) || (numel(sContacts) ~= 1) || ~all(isfield(sContacts, ctFields))
        error('Directional electrode model: field "Contacts" must be a structure with fields Index, Angle_deg and Z_m.');
    end
    nContacts = numel(sContacts.Index);
    if (nContacts == 0)
        error('Directional electrode model: the model has no contacts.');
    end
    for i = 1:length(ctFields)
        val = sContacts.(ctFields{i});
        if ~isnumeric(val) || ~isreal(val) || ~isvector(val) || (numel(val) ~= nContacts) || any(~isfinite(val))
            error('Directional electrode model: Contacts.Index, Contacts.Angle_deg and Contacts.Z_m must be vectors of finite values of the same length.');
        end
        sContacts.(ctFields{i}) = double(val(:)');
    end
    if any(sContacts.Index < 1) || any(sContacts.Index ~= round(sContacts.Index)) || (length(unique(sContacts.Index)) ~= nContacts)
        error('Directional electrode model: Contacts.Index must contain different positive integers.');
    end
    sModel.Contacts = sContacts;
end


%% ===== LAYOUT FROM RULES =====
% Table of contacts for a layout in columns: C columns around the shaft, N contacts per column, same axial pitch
% Contacts are numbered column by column: all the contacts of column 1 from the tip, then column 2, etc.
% INPUTS:
%    - ColumnAngles : [1 x C] angle of each column, in degrees, in the order of numbering
%    - ColumnFirstZ : [1 x C] or scalar, axial position of the first contact of each column, in meters
%    - Pitch        : Axial distance between two contacts of a column, in meters
%    - NPerColumn   : Number of contacts per column
function sContacts = LayoutFromRules(ColumnAngles, ColumnFirstZ, Pitch, NPerColumn)
    nCol = length(ColumnAngles);
    if isscalar(ColumnFirstZ)
        ColumnFirstZ = repmat(ColumnFirstZ, 1, nCol);
    elseif (length(ColumnFirstZ) ~= nCol)
        error('ColumnFirstZ must be a scalar or have one value per column.');
    end
    sContacts.Index     = 1:(nCol * NPerColumn);
    sContacts.Angle_deg = reshape(repmat(ColumnAngles(:)', NPerColumn, 1), 1, []);
    sContacts.Z_m       = reshape(bst_bsxfun(@plus, ColumnFirstZ(:)', Pitch * (0:NPerColumn-1)'), 1, []);
end


%% ===== HELPERS =====
% Positive finite real scalar
function isOk = IsPositiveScalar(x)
    isOk = isnumeric(x) && isscalar(x) && isreal(x) && isfinite(x) && (x > 0);
end
