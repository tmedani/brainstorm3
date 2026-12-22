function varargout = channel_directional(varargin)
% CHANNEL_DIRECTIONAL: Directional depth electrodes: contacts placed around the shaft (e.g. DiSc arrays).
%
% USAGE:  sModel    = channel_directional('ReadModel', ModelFile)
%         sModel    = channel_directional('CheckModel', sModel)
%                     channel_directional('SaveModel', ModelFile, sModel)
%         sContacts = channel_directional('LayoutFromRules', ColumnAngles, ColumnFirstZ, Pitch, NPerColumn)
%         [Channel, sElec, Info] = channel_directional('PlaceContacts', sModel, Tip, Entry, Roll, OPTIONS)
%         [u, e1, e2, Info]      = channel_directional('GetFrame', Tip, Entry, RefDir)
%         sSurf     = channel_directional('CreateShaft', sModel, Tip, Entry, OPTIONS)
%         [ChannelFile, ShaftFile, Info] = channel_directional('AddToStudy', iStudy, sModel, Tip, Entry, Roll, OPTIONS)
%         isDir     = channel_directional('IsDirectional', Channels, sElec)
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
%
% PLACEMENT (PlaceContacts):
%    - Tip   : [3x1] position of the model origin (z=0), in meters, in the coordinates of the channel file (SCS)
%    - Entry : [3x1] other point on the axis of the shaft, in meters. Axis u = (Entry-Tip)/|Entry-Tip|
%    - Roll  : Rotation of the electrode around its axis, in degrees (default 0)
%    - Angle 0 is the reference direction RefDir (default [1;0;0] = SCS +x, anterior) projected on the plane
%      normal to the axis (vector e1). Angles increase right-handed about u (e2 = u x e1): counterclockwise
%      when looking from the entry towards the tip.
%    - If the axis is within 8 degrees of RefDir, the projection is not reliable: SCS +z is used instead
%      (+y if the axis is also within 8 degrees of +z). Info.RefDirUsed and Info.Warnings say so, and
%      AddToStudy saves it in the history of the channel file. To avoid this, choose another RefDir.
%    - Contact i: Loc = Tip + Z_m(i)*u + ContactRadius*n(i), with n(i) = cos(a)*e1 + sin(a)*e2,
%      a = Angle_deg(i) + Roll. The unit vector n(i) (outward normal) is saved in Channel(i).Orient.
%      The 3D display draws SEEG contacts as cylinders along the axis: it does not use Orient.
%    - OPTIONS: ElecName ('A': channel names <ElecName><Index>), RefDir ([1;0;0]),
%      ContactRadius (model value), ShaftLength (|Entry-Tip|), Color (first color of the iEEG panel)
%
% SHAFT SURFACE (CreateShaft):
%    Closed surface of the shaft, with outward normals, in meters: cylinder of diameter ElecDiameter from
%    the model origin to the entry (or ShaftLength), flat top, and a flat tip or a cone tip below the origin.
%    It can be used as a surface of a FEM mesh.
%    OPTIONS: ElecName ('A'), RefDir ([1;0;0]), ShaftLength (|Entry-Tip|), NSides (32 facets around the axis)
%
% DATABASE (AddToStudy):
%    Add the contacts and the IntraElectrodes entry to the channel file of study iStudy (created if needed),
%    and the shaft surface to the anatomy of the subject (if OPTIONS.AddShaft=1, default).
%    - The channels already in the study are kept, and an existing channel file keeps its name.
%    - Refused, before any file is written: a channel, a group or an electrode with the same name (case is
%      ignored), a study that contains recordings, a channel file shared by several folders (subject option
%      "default channel file"), a channel file with SSP projectors.
%    - Subject that uses the default anatomy: contacts added, shaft surface not added (warning in Info).
%    OPTIONS: options of PlaceContacts and CreateShaft, AddShaft (1). Default color: next color of the
%    iEEG panel.
%
% DIRECTIONAL ELECTRODE IN THE iEEG PANEL (IsDirectional):
%    Returns 1 if all the contacts have an Orient vector perpendicular to the axis of the electrode
%    (Brainstorm does not set Orient for other SEEG contacts). The iEEG panel uses it to keep the menus
%    "Use default positions" and "(SEEG) Project on electrode" from moving the contacts onto the axis.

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


%% ===== GET FRAME =====
% Frame of the electrode: u = axis from the tip to the entry, e1 = angle 0, e2 = angle 90 degrees
function [u, e1, e2, Info] = GetFrame(Tip, Entry, RefDir)
    if (nargin < 3) || isempty(RefDir)
        RefDir = [1;0;0];
    end
    if ~IsPoint(Tip) || ~IsPoint(Entry)
        error('Tip and Entry must be two points [x;y;z] with finite values.');
    end
    Tip = double(Tip(:));
    Entry = double(Entry(:));
    if any(abs([Tip; Entry]) > 1)
        error('Tip and Entry must be in meters (coordinates larger than 1 m).');
    end
    if ~IsPoint(RefDir) || (sqrt(sum(RefDir(:).^2)) == 0)
        error('RefDir must be a non-zero vector [x;y;z].');
    end
    Info.Warnings = {};
    u = Entry - Tip;
    Info.Distance = sqrt(sum(u.^2));
    if (Info.Distance < 1e-6)
        error('Tip and Entry must be different points.');
    end
    u = u / Info.Distance;
    % Reference direction for angle 0: replaced if almost parallel to the axis
    ref = double(RefDir(:)) / sqrt(sum(RefDir(:).^2));
    if (abs(u' * ref) > cosd(8))
        refAsked = ref;
        ref = [0;0;1];
        if (abs(u' * ref) > cosd(8))
            ref = [0;1;0];
        end
        Info.Warnings{end+1} = sprintf(['Axis of the electrode at %1.1f degrees of the reference direction [%g;%g;%g]: ' ...
            'angle 0 defined from [%g;%g;%g] instead.'], acosd(min(1, abs(u' * refAsked))), refAsked, ref);
    end
    e1 = ref - (u' * ref) * u;
    e1 = e1 / sqrt(sum(e1.^2));
    e2 = cross(u, e1);
    Info.RefDirUsed = ref;
end


%% ===== PLACE CONTACTS =====
% Positions and outward normals of the contacts of a model placed in the head
% OUTPUTS:
%    - Channel : [1xN] channel structures (db_template('channeldesc')): Loc in meters, Orient = unit vectors
%    - sElec   : IntraElectrodes entry (db_template('intraelectrode')), used for display in the iEEG panel
%    - Info    : Frame (u, e1, e2, RefDirUsed), angles of the contacts, shaft length, warnings
function [Channel, sElec, Info] = PlaceContacts(sModel, Tip, Entry, Roll, OPTIONS)
    % Default options
    Def = struct('ElecName',      'A', ...
                 'RefDir',        [1;0;0], ...
                 'ContactRadius', [], ...
                 'ShaftLength',   [], ...
                 'Color',         []);
    if (nargin < 5) || isempty(OPTIONS)
        OPTIONS = Def;
    else
        OPTIONS = struct_copy_fields(Def, OPTIONS, 1);
    end
    if (nargin < 4) || isempty(Roll)
        Roll = 0;
    end
    if ~isnumeric(Roll) || ~isscalar(Roll) || ~isreal(Roll) || ~isfinite(Roll)
        error('Roll must be a finite value in degrees.');
    end
    if ischar(sModel)
        sModel = ReadModel(sModel);
    else
        sModel = CheckModel(sModel);
    end
    if isempty(OPTIONS.ElecName) || ~ischar(OPTIONS.ElecName)
        error('The electrode name is empty.');
    end
    if ~isempty(OPTIONS.ContactRadius) && ~IsPositiveScalar(OPTIONS.ContactRadius)
        error('Option ContactRadius must be a positive value in meters.');
    end
    if ~isempty(OPTIONS.ShaftLength) && ~IsPositiveScalar(OPTIONS.ShaftLength)
        error('Option ShaftLength must be a positive value in meters.');
    end
    % Frame of the electrode
    [u, e1, e2, Info] = GetFrame(Tip, Entry, OPTIONS.RefDir);
    Tip = double(Tip(:));
    % Contact positions and normals
    Angle = sModel.Contacts.Angle_deg + Roll;
    Z = sModel.Contacts.Z_m;
    ContactRadius = sModel.ContactRadius;
    if ~isempty(OPTIONS.ContactRadius)
        ContactRadius = OPTIONS.ContactRadius;
    end
    Orient = e1 * cosd(Angle) + e2 * sind(Angle);
    Loc = bst_bsxfun(@plus, Tip, u * Z + ContactRadius * Orient);
    % Length of the shaft
    if isempty(OPTIONS.ShaftLength)
        ShaftLength = Info.Distance;
    else
        ShaftLength = OPTIONS.ShaftLength;
    end
    if (min(Z) < 0) || (max(Z) > ShaftLength)
        Info.Warnings{end+1} = sprintf('Contacts from z = %1.3f to %1.3f mm, but the shaft is from 0 to %1.3f mm.', 1000*min(Z), 1000*max(Z), 1000*ShaftLength);
    end
    % Channel structures
    nContacts = length(Z);
    Channel = repmat(db_template('channeldesc'), 1, nContacts);
    for i = 1:nContacts
        Channel(i).Name    = sprintf('%s%d', OPTIONS.ElecName, sModel.Contacts.Index(i));
        Channel(i).Comment = sprintf('%s: angle %g deg, z %1.3f mm', sModel.Model, mod(sModel.Contacts.Angle_deg(i), 360), 1000*Z(i));
        Channel(i).Type    = sModel.Type;
        Channel(i).Group   = OPTIONS.ElecName;
        Channel(i).Loc     = Loc(:,i);
        Channel(i).Orient  = Orient(:,i);
        Channel(i).Weight  = 1;
    end
    % Electrode: display properties for the iEEG panel
    % The panel draws ring contacts: ContactSpacing = smallest axial distance between two contacts
    ContactSpacing = sModel.ContactSpacing;
    if isempty(ContactSpacing)
        dz = diff(unique(round(Z * 1e9) / 1e9));
        if ~isempty(dz)
            ContactSpacing = min(dz);
        end
    end
    if isempty(OPTIONS.Color)
        ColorTable = panel_ieeg('GetElectrodeColorTable');
        OPTIONS.Color = ColorTable(1,:);
    end
    sElec = db_template('intraelectrode');
    sElec.Name            = OPTIONS.ElecName;
    sElec.Type            = sModel.Type;
    sElec.Model           = sModel.Model;
    sElec.Loc             = [Tip, Tip + u * ShaftLength];
    sElec.Color           = OPTIONS.Color;
    sElec.ContactNumber   = nContacts;
    sElec.ContactSpacing  = ContactSpacing;
    sElec.ContactDiameter = sModel.ContactDiameter;
    sElec.ContactLength   = sModel.ContactDiameter;
    sElec.ElecDiameter    = sModel.ElecDiameter;
    sElec.ElecLength      = ShaftLength;
    sElec.Visible         = 1;
    % Information
    Info.u = u;
    Info.e1 = e1;
    Info.e2 = e2;
    Info.Roll = Roll;
    Info.Angle_deg = Angle;
    Info.ContactRadius = ContactRadius;
    Info.ShaftLength = ShaftLength;
    for i = 1:length(Info.Warnings)
        disp(['BST> channel_directional: ' Info.Warnings{i}]);
    end
end


%% ===== CREATE SHAFT =====
% Closed surface of the shaft, with outward normals (db_template('surfacemat'), meters)
function sSurf = CreateShaft(sModel, Tip, Entry, OPTIONS)
    % Default options
    Def = struct('ElecName',    'A', ...
                 'RefDir',      [1;0;0], ...
                 'ShaftLength', [], ...
                 'NSides',      32);
    if (nargin < 4) || isempty(OPTIONS)
        OPTIONS = Def;
    else
        OPTIONS = struct_copy_fields(Def, OPTIONS, 1);
    end
    if ischar(sModel)
        sModel = ReadModel(sModel);
    else
        sModel = CheckModel(sModel);
    end
    if ~IsPositiveScalar(OPTIONS.NSides) || (OPTIONS.NSides < 8) || (OPTIONS.NSides ~= round(OPTIONS.NSides))
        error('NSides must be an integer >= 8.');
    end
    if ~isempty(OPTIONS.ShaftLength) && ~IsPositiveScalar(OPTIONS.ShaftLength)
        error('Option ShaftLength must be a positive value in meters.');
    end
    % Frame of the electrode
    [u, e1, e2, Info] = GetFrame(Tip, Entry, OPTIONS.RefDir);
    Tip = double(Tip(:));
    if isempty(OPTIONS.ShaftLength)
        ShaftLength = Info.Distance;
    else
        ShaftLength = OPTIONS.ShaftLength;
    end
    % Size of the surface: refuse before allocating it
    R = sModel.ElecDiameter / 2;
    nRings = max(2, ceil(ShaftLength / (2*pi*R/OPTIONS.NSides)) + 1);
    nVert = nRings * OPTIONS.NSides + 2;
    if (nVert > 1e6)
        error(sprintf('The shaft surface would have %d vertices (maximum 1e6): reduce NSides or ShaftLength.', nVert));
    end
    % Surface in the frame of the electrode, then in the coordinates of the head
    if strcmpi(sModel.TipShape, 'cone')
        TipLength = sModel.TipLength;
    else
        TipLength = 0;
    end
    [VertLocal, Faces] = TessShaft(R, ShaftLength, OPTIONS.NSides, TipLength);
    Vertices = bst_bsxfun(@plus, Tip', VertLocal(:,1) * e1' + VertLocal(:,2) * e2' + VertLocal(:,3) * u');
    % Surface structure
    sSurf = db_template('surfacemat');
    sSurf.Comment  = ['shaft_' OPTIONS.ElecName];
    sSurf.Vertices = Vertices;
    sSurf.Faces    = Faces;
    sSurf = bst_history('add', sSurf, 'directional', sprintf('Shaft of electrode %s, model %s, tip [%1.2f %1.2f %1.2f] mm, entry [%1.2f %1.2f %1.2f] mm', ...
        OPTIONS.ElecName, GetModelName(sModel), 1000 * Tip, 1000 * Entry(:)));
end


%% ===== TESSELLATE SHAFT =====
% Cylinder of radius R from z=0 to z=L along +z, nSides facets around the axis, closed at both ends
% TipLength > 0: cone tip from z=0 to z=-TipLength
% Edges along the axis have about the same length as the edges around the axis
function [Vertices, Faces] = TessShaft(R, L, nSides, TipLength)
    theta = 2*pi * (0:nSides-1)' / nSides;
    zRings = linspace(0, L, max(2, ceil(L / (2*pi*R/nSides)) + 1))';
    nRings = length(zRings);
    % Vertices of the rings
    Vertices = zeros(nRings * nSides, 3);
    for k = 1:nRings
        Vertices((k-1)*nSides + (1:nSides), :) = [R*cos(theta), R*sin(theta), repmat(zRings(k), nSides, 1)];
    end
    % Faces between the rings
    Faces = zeros(2 * nSides * (nRings-1), 3);
    iNext = [2:nSides, 1]';
    iSide = (1:nSides)';
    for k = 1:nRings-1
        a = (k-1) * nSides;
        b = k * nSides;
        iFace = 2*nSides*(k-1) + (1:2:2*nSides);
        Faces(iFace,:)   = [a + iSide, a + iNext, b + iNext];
        Faces(iFace+1,:) = [a + iSide, b + iNext, b + iSide];
    end
    % Top (entry end): fan around a center vertex
    Vertices(end+1,:) = [0, 0, L];
    a = (nRings-1) * nSides;
    Faces = [Faces; a + iSide, a + iNext, repmat(size(Vertices,1), nSides, 1)];
    % Tip: fan around the center (flat) or around the apex of the cone
    Vertices(end+1,:) = [0, 0, -TipLength];
    Faces = [Faces; iNext, iSide, repmat(size(Vertices,1), nSides, 1)];
end


%% ===== ADD TO STUDY =====
% Add a directional electrode to the channel file of a study, and its shaft to the anatomy of the subject
% All the checks are done before the first file is written
function [ChannelFile, ShaftFile, Info] = AddToStudy(iStudy, sModel, Tip, Entry, Roll, OPTIONS)
    if (nargin < 6) || isempty(OPTIONS)
        OPTIONS = struct();
    end
    if (nargin < 5) || isempty(Roll)
        Roll = 0;
    end
    if ~isfield(OPTIONS, 'AddShaft') || isempty(OPTIONS.AddShaft)
        OPTIONS.AddShaft = 1;
    end
    if ~isfield(OPTIONS, 'ElecName') || isempty(OPTIONS.ElecName)
        OPTIONS.ElecName = 'A';
    end
    if ischar(sModel)
        sModel = ReadModel(sModel);
    else
        sModel = CheckModel(sModel);
    end
    ChannelFile = '';
    ShaftFile = '';
    % ===== CHECK STUDY =====
    sStudy = bst_get('Study', iStudy);
    if isempty(sStudy)
        error(sprintf('Study #%d does not exist.', iStudy));
    end
    if ~isempty(sStudy.Data)
        error(['Study "' sStudy.Name '" contains recordings: add the electrode before importing the recordings, or in another folder.']);
    end
    % Channel file shared by several folders: the channel file of this folder is not used
    [tmp, iChanStudy] = bst_get('ChannelForStudy', iStudy);
    if ~isequal(iChanStudy, iStudy)
        error(['The subject of study "' sStudy.Name '" uses a channel file shared by all its folders: ' ...
               'directional electrodes need one channel file per folder (subject properties > channel file).']);
    end
    % Get the existing channel file, or create a new one
    isNewFile = isempty(sStudy.Channel);
    if ~isNewFile
        ChannelMat = in_bst_channel(sStudy.Channel(1).FileName);
    else
        ChannelMat = db_template('channelmat');
        ChannelMat.Comment = sModel.Type;
    end
    if isfield(ChannelMat, 'Projector') && ~isempty(ChannelMat.Projector)
        error('The channel file of this study contains SSP projectors: they would not match the new channels.');
    end
    if ~isfield(ChannelMat, 'IntraElectrodes') || isempty(ChannelMat.IntraElectrodes)
        ChannelMat.IntraElectrodes = repmat(db_template('intraelectrode'), 1, 0);
    end
    % Check names (the iEEG panel groups the contacts by name, ignoring the case)
    if ~isempty(ChannelMat.IntraElectrodes) && any(strcmpi(OPTIONS.ElecName, {ChannelMat.IntraElectrodes.Name}))
        error(['Electrode "' OPTIONS.ElecName '" already exists in this study: choose another name.']);
    end
    if ~isempty(ChannelMat.Channel) && any(strcmpi(OPTIONS.ElecName, {ChannelMat.Channel.Group}))
        error(['Channels of group "' OPTIONS.ElecName '" already exist in this study: choose another electrode name.']);
    end
    % Default color: next color of the iEEG panel
    if ~isfield(OPTIONS, 'Color') || isempty(OPTIONS.Color)
        ColorTable = panel_ieeg('GetElectrodeColorTable');
        OPTIONS.Color = ColorTable(mod(length(ChannelMat.IntraElectrodes), size(ColorTable,1)) + 1, :);
    end
    % ===== CONTACTS AND SHAFT =====
    [Channel, sElec, Info] = PlaceContacts(sModel, Tip, Entry, Roll, OPTIONS);
    if ~isempty(ChannelMat.Channel)
        iExist = find(ismember(lower({Channel.Name}), lower({ChannelMat.Channel.Name})));
        if ~isempty(iExist)
            error(['Channel "' Channel(iExist(1)).Name '" already exists in this study: choose another electrode name.']);
        end
    end
    if ~isempty(ChannelMat.IntraElectrodes) && ~isequal(sort(fieldnames(sElec)), sort(fieldnames(ChannelMat.IntraElectrodes)))
        error('The electrodes of this channel file have other fields than db_template(''intraelectrode'').');
    end
    % Shaft surface: built before saving anything
    sSurf = [];
    iSubject = [];
    if OPTIONS.AddShaft
        [sSubject, iSubject] = bst_get('Subject', sStudy.BrainStormSubject);
        if sSubject.UseDefaultAnat
            Info.Warnings{end+1} = ['Subject "' sSubject.Name '" uses the default anatomy: the shaft surface is not added.'];
            disp(['BST> channel_directional: ' Info.Warnings{end}]);
        else
            sSurf = CreateShaft(sModel, Tip, Entry, OPTIONS);
        end
    end
    % ===== SAVE CHANNEL FILE =====
    if ~isempty(ChannelMat.Channel)
        ChannelMat.Channel = [ChannelMat.Channel, orderfields(Channel, ChannelMat.Channel(1))];
    else
        ChannelMat.Channel = Channel;
    end
    if ~isempty(ChannelMat.IntraElectrodes)
        sElec = orderfields(sElec, ChannelMat.IntraElectrodes);
    end
    ChannelMat.IntraElectrodes = [ChannelMat.IntraElectrodes, sElec];
    % History
    ChannelMat = bst_history('add', ChannelMat, 'directional', sprintf(['Added electrode %s: model %s, %d contacts, tip [%1.2f %1.2f %1.2f] mm, ' ...
        'entry [%1.2f %1.2f %1.2f] mm, roll %g deg, angle 0 from [%g;%g;%g]'], ...
        OPTIONS.ElecName, GetModelName(sModel), length(Channel), 1000 * Tip(:), 1000 * Entry(:), Roll, Info.RefDirUsed));
    if ~isempty(sModel.Status)
        ChannelMat = bst_history('add', ChannelMat, 'directional', ['Model status: ' sModel.Status]);
    end
    if isNewFile
        % New file: db_set_channel names it and adds the number of channels to the comment
        ChannelFile = db_set_channel(iStudy, ChannelMat, 2, 0);
    else
        % Existing file: saved with the same name (all the previous channels are in ChannelMat)
        ChannelFile = sStudy.Channel(1).FileName;
        ChannelMat.Comment = sprintf('%s (%d)', str_remove_parenth(ChannelMat.Comment, '('), length(ChannelMat.Channel));
        bst_save(file_fullpath(ChannelFile), ChannelMat, 'v7');
        db_reload_studies(iStudy);
    end
    % ===== SAVE SHAFT =====
    if ~isempty(sSurf)
        try
            ShaftFile = db_add(iSubject, sSurf);
        catch e
            error(['The contacts were saved in ' ChannelFile ', but the shaft surface could not be saved: ' e.message 10 ...
                   'Create it with channel_directional(''CreateShaft'') and import it in the anatomy of the subject.']);
        end
    end
end


%% ===== IS DIRECTIONAL =====
% Returns 1 if all the contacts have a unit Orient vector perpendicular to the axis of the electrode
% INPUTS:
%    - Channels : Channel structures of the contacts of one electrode
%    - sElec    : IntraElectrodes entry of this electrode (Loc = [tip, entry])
function isDir = IsDirectional(Channels, sElec)
    isDir = 0;
    if isempty(Channels) || isempty(sElec) || (size(sElec.Loc, 2) < 2)
        return;
    end
    u = sElec.Loc(:,2) - sElec.Loc(:,1);
    if (sqrt(sum(u.^2)) == 0)
        return;
    end
    u = u / sqrt(sum(u.^2));
    for i = 1:length(Channels)
        Orient = Channels(i).Orient;
        if (numel(Orient) ~= 3) || any(~isfinite(Orient(:))) || (abs(sqrt(sum(Orient(:).^2)) - 1) > 1e-3) || (abs(Orient(:)' * u) > 0.1)
            return;
        end
    end
    isDir = 1;
end


%% ===== HELPERS =====
% Positive finite real scalar
function isOk = IsPositiveScalar(x)
    isOk = isnumeric(x) && isscalar(x) && isreal(x) && isfinite(x) && (x > 0);
end

% Point [x;y;z] with finite real values
function isOk = IsPoint(x)
    isOk = isnumeric(x) && (numel(x) == 3) && isreal(x) && all(isfinite(x(:)));
end

% Name and version of the model, for the history of the files
function strModel = GetModelName(sModel)
    strModel = sModel.Model;
    if ~isempty(sModel.Version)
        strModel = [strModel ' ' sModel.Version];
    end
end
