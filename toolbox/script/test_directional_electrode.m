function test_directional_electrode(TestDir, TestNames)
% TEST_DIRECTIONAL_ELECTRODE: Tests of the directional depth electrodes (channel_directional).
%
% USAGE:  test_directional_electrode(TestDir, TestNames='all')
%
% INPUTS:
%    - TestDir   : Folder where the tests create a new sub-folder "test_directional_<id>" for the test
%                  database and the temporary files (deleted at the end of the run)
%    - TestNames : Name or cell array of names of tests to run (without the "test_" prefix), or 'all'
%
% EXAMPLE (headless):
%    Start Matlab in the brainstorm3 folder, then:
%    matlab -batch "addpath('toolbox/script'); test_directional_electrode(fullfile(tempdir, 'bst_test_directional'), 'all')"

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


%% ===== PARSE INPUTS =====
if (nargin < 1) || isempty(TestDir)
    error('You must specify a test folder in input.');
end
if (nargin < 2) || isempty(TestNames)
    TestNames = 'all';
end
% List of all the tests, in execution order
AllTests = GetTestList();
if ischar(TestNames) && strcmpi(TestNames, 'all')
    TestNames = AllTests;
elseif ischar(TestNames)
    TestNames = {TestNames};
end
iUnknown = find(~ismember(TestNames, AllTests));
if ~isempty(iUnknown)
    error(['Unknown test(s): ' strjoin(TestNames(iUnknown), ', ')]);
end

%% ===== START BRAINSTORM =====
% New folder (database and temporary files) and protocol name for each run: nothing else is modified or deleted
if ~isdir(TestDir)
    mkdir(TestDir);
end
BrainstormHomeDir = fileparts(fileparts(fileparts(which(mfilename))));
RunDir = PrepareRunDir(TestDir);
BrainstormDbDir = fullfile(RunDir, 'brainstorm_db');
mkdir(BrainstormDbDir);
[tmp, RunName] = fileparts(RunDir);
ProtocolName = ['TestDirectional_' strrep(RunName, 'test_directional_', '')];
% Start Brainstorm without GUI, if it is not already running
% The user preferences (brainstorm.mat: database folder, list of protocols) are restored at the end
% Use the copy of Brainstorm that contains this script, and add all its folders to the path
addpath(BrainstormHomeDir);
isStarted = ~brainstorm('status');
UserDbFile = '';
BackupDbFile = '';
UserProtocol = '';
if isStarted
    brainstorm setpath;
    UserDbFile = bst_fullfile(bst_get('BrainstormUserDir'), 'brainstorm.mat');
    if file_exist(UserDbFile)
        BackupDbFile = [tempname(TestDir) '_brainstorm_user_backup.mat'];
        copyfile(UserDbFile, BackupDbFile, 'f');
    end
elseif (bst_get('iProtocol') > 0)
    % Brainstorm already running: protocol selected by the user (by name: the list of protocols can change)
    UserProtocol = bst_get('ProtocolInfo');
    UserProtocol = UserProtocol.Comment;
end
% Cleanup at the end, even if the tests are interrupted
cleanTests = onCleanup(@() CleanupTests(isStarted, ProtocolName, RunDir, UserProtocol, UserDbFile, BackupDbFile));
if isStarted
    bst_startup(BrainstormHomeDir, -1, BrainstormDbDir);
end
if ~isempty(bst_get('Protocol', ProtocolName))
    error(['A protocol "' ProtocolName '" already exists.']);
end
gui_brainstorm('CreateProtocol', ProtocolName, 0, 0, BrainstormDbDir);

%% ===== RUN TESTS =====
ctx.TestDir = RunDir;
ctx.DbDir = BrainstormDbDir;
ctx.ProtocolName = ProtocolName;
isFailed = false(1, length(TestNames));
for iTest = 1:length(TestNames)
    tStart = tic;
    try
        feval(['test_' TestNames{iTest}], ctx);
        fprintf('PASS %s (%.1f s)\n', TestNames{iTest}, toc(tStart));
    catch e
        isFailed(iTest) = 1;
        fprintf('FAIL %s: %s\n', TestNames{iTest}, e.message);
        for iStack = 1:min(length(e.stack), 5)
            fprintf('       at %s (line %d)\n', e.stack(iStack).name, e.stack(iStack).line);
        end
    end
end
fprintf('\ntest_directional_electrode: %d passed, %d failed\n', nnz(~isFailed), nnz(isFailed));
if any(isFailed)
    error('test_directional_electrode: %d test(s) failed: %s', nnz(isFailed), strjoin(TestNames(isFailed), ', '));
end
end


%% ===== PREPARE FOLDER OF THE RUN =====
% Creates a new empty folder TestDir/test_directional_<unique id> for the test database and the temporary files
% Existing folders are never deleted
function RunDir = PrepareRunDir(TestDir)
    [tmp, UniqueId] = fileparts(tempname(TestDir));
    RunDir = fullfile(TestDir, ['test_directional_' UniqueId]);
    if isdir(RunDir)
        error(['Folder already exists: ' RunDir]);
    end
    mkdir(RunDir);
end

%% ===== CLEANUP =====
% Delete the test protocol (only if it is in the folder of the run) and the folder created by this run
% Brainstorm started by the tests: stopped, preferences of the user restored
% Brainstorm already running: the protocol of the user is selected again
function CleanupTests(isStarted, ProtocolName, RunDir, UserProtocol, UserDbFile, BackupDbFile)
    if brainstorm('status')
        if IsRunProtocol(ProtocolName, RunDir)
            gui_brainstorm('DeleteProtocol', ProtocolName);
        end
        if ~isempty(UserProtocol) && ~isempty(bst_get('Protocol', UserProtocol))
            gui_brainstorm('SetCurrentProtocol', bst_get('Protocol', UserProtocol));
        end
    end
    if isStarted
        if brainstorm('status')
            brainstorm stop;
        end
        if ~isempty(BackupDbFile)
            copyfile(BackupDbFile, UserDbFile, 'f');
            delete(BackupDbFile);
        elseif file_exist(UserDbFile)
            % First start of Brainstorm on this computer: no preferences to restore
            delete(UserDbFile);
        end
    end
    if isdir(RunDir)
        rmdir(RunDir, 's');
    end
end

%% ===== IS PROTOCOL OF THE RUN =====
% Returns 1 if the protocol exists and its folders are in the folder of the run
function isRun = IsRunProtocol(ProtocolName, RunDir)
    global GlobalData;
    isRun = 0;
    iProtocol = bst_get('Protocol', ProtocolName);
    if isempty(iProtocol)
        return;
    end
    sProtocol = GlobalData.DataBase.ProtocolInfo(iProtocol);
    RunDir = [GetCanonicalPath(RunDir) '/'];
    if ispc
        isRun = strncmpi(GetCanonicalPath(sProtocol.SUBJECTS), RunDir, length(RunDir)) && strncmpi(GetCanonicalPath(sProtocol.STUDIES), RunDir, length(RunDir));
    else
        isRun = strncmp(GetCanonicalPath(sProtocol.SUBJECTS), RunDir, length(RunDir)) && strncmp(GetCanonicalPath(sProtocol.STUDIES), RunDir, length(RunDir));
    end
end

% Absolute path without "." or "..", with "/" separators
function p = GetCanonicalPath(p)
    p = file_win2unix(char(java.io.File(p).getCanonicalPath()));
end


%% ===== TEST LIST =====
function AllTests = GetTestList()
    AllTests = {'model_rules', 'model_check', 'model_files', 'model_json_example'};
    AllTests = [AllTests, {'place_convention', 'place_oblique', 'place_roll', 'place_frame', 'place_inputs', 'place_structures'}];
    AllTests = [AllTests, {'shaft_closed', 'shaft_cone', 'shaft_position', 'shaft_inputs'}];
    AllTests = [AllTests, {'db_add', 'db_second_electrode', 'db_existing_file', 'db_refuse', 'db_no_partial_add', 'db_shared_channel', 'db_default_anat'}];
    AllTests = [AllTests, {'panel_is_directional'}];
    AllTests = [AllTests, {'process_add', 'process_refdir', 'process_errors'}];
end


%% ===== TEST: LAYOUT FROM RULES =====
% 8 columns every 45 degrees, 16 contacts per column, pitch 0.5 mm, odd columns 0.25 mm higher
function test_model_rules(ctx)
    mm = 1e-3;
    ColAngles = 0:45:315;
    FirstZ = 1.75*mm + 0.25*mm * mod(0:7, 2);
    sContacts = channel_directional('LayoutFromRules', ColAngles, FirstZ, 0.5*mm, 16);
    assert(isequal(sContacts.Index, 1:128), 'Contacts must be numbered 1 to 128.');
    % Contacts numbered column by column
    for iCol = 1:8
        iCont = (iCol-1)*16 + (1:16);
        assert(all(sContacts.Angle_deg(iCont) == ColAngles(iCol)), sprintf('Wrong angle in column %d.', iCol));
        assert(max(abs(sContacts.Z_m(iCont) - (FirstZ(iCol) + 0.5*mm*(0:15)))) < 1e-15, sprintf('Wrong axial positions in column %d.', iCol));
    end
    % Same first position for all the columns
    sContacts = channel_directional('LayoutFromRules', [0 120 240], 1*mm, 2*mm, 3);
    assert(isequal(sContacts.Z_m, repmat([1 3 5]*mm, 1, 3)), 'Scalar ColumnFirstZ: wrong axial positions.');
    AssertError(@() channel_directional('LayoutFromRules', [0 90 180], [1 2]*mm, 1*mm, 2), 'one value per column');
end


%% ===== TEST: CHECK MODEL =====
function test_model_check(ctx)
    sModel = GetTestModel();
    % Optional fields added with their default values
    sCheck = channel_directional('CheckModel', sModel);
    assert(strcmp(sCheck.TipShape, 'flat') && (sCheck.TipLength == 0) && strcmp(sCheck.Type, 'SEEG') && isempty(sCheck.ElecLength), ...
        'Wrong default values of the optional fields.');
    % Column vectors are converted to row vectors
    sModel2 = sModel;
    sModel2.Contacts.Z_m = sModel.Contacts.Z_m(:);
    sCheck2 = channel_directional('CheckModel', sModel2);
    assert(isequal(size(sCheck2.Contacts.Z_m), [1 length(sModel.Contacts.Index)]), 'Contacts.Z_m must be a row vector.');
    % Model with one contact
    sOne = sModel;
    sOne.Contacts = struct('Index', 1, 'Angle_deg', 90, 'Z_m', 1e-3);
    sOne = channel_directional('CheckModel', sOne);
    assert(isequal(sOne.Contacts.Index, 1), 'Model with one contact refused.');
    % Errors
    sBad = rmfield(sModel, 'ContactRadius');
    AssertError(@() channel_directional('CheckModel', sBad), 'missing fields: ContactRadius');
    sBad = sModel;  sBad.ElecDiameter = -1;
    AssertError(@() channel_directional('CheckModel', sBad), '"ElecDiameter" must be a positive value');
    sBad = sModel;  sBad.Contacts.Z_m(end) = [];
    AssertError(@() channel_directional('CheckModel', sBad), 'same length');
    sBad = sModel;  sBad.Contacts = struct('Index', [1 2 3 4], 'Angle_deg', [0 90 180 270], 'Z_m', [1 2; 3 4]*1e-3);
    AssertError(@() channel_directional('CheckModel', sBad), 'vectors of finite values');
    sBad = sModel;  sBad.Contacts.Index(2) = sBad.Contacts.Index(1);
    AssertError(@() channel_directional('CheckModel', sBad), 'different positive integers');
    sBad = sModel;  sBad.Contacts.Angle_deg(3) = NaN;
    AssertError(@() channel_directional('CheckModel', sBad), 'finite values');
    sBad = sModel;  sBad.TipShape = 'sphere';
    AssertError(@() channel_directional('CheckModel', sBad), '"flat" or "cone"');
    sBad = sModel;  sBad.TipShape = 'cone';  sBad.TipLength = NaN;
    AssertError(@() channel_directional('CheckModel', sBad), '"TipLength"');
    sBad = sModel;  sBad.Type = 'ECOG';
    AssertError(@() channel_directional('CheckModel', sBad), '"Type" must be "SEEG"');
end


%% ===== TEST: MODEL FILES =====
% Save and read the model in .json and .mat files, in a folder with spaces: same contents
function test_model_files(ctx)
    sModel = channel_directional('CheckModel', GetTestModel());
    sModel.Version = '1.0';
    sModel.ElecLength = 0.01;
    fExt = {'.json', '.mat'};
    ModelDir = bst_fullfile(ctx.TestDir, 'model files');
    mkdir(ModelDir);
    for i = 1:length(fExt)
        ModelFile = bst_fullfile(ModelDir, ['model test' fExt{i}]);
        channel_directional('SaveModel', ModelFile, sModel);
        sRead = channel_directional('ReadModel', ModelFile);
        assert(isequal(sort(fieldnames(sRead)), sort(fieldnames(sModel))), ['Different fields after reading the ' fExt{i} ' file.']);
        assert(strcmp(sRead.Model, sModel.Model) && strcmp(sRead.Version, sModel.Version) && strcmp(sRead.TipShape, sModel.TipShape), ...
            ['Different text fields after reading the ' fExt{i} ' file.']);
        assert(isequal(sRead.Contacts.Index, sModel.Contacts.Index), ['Different contact numbers after reading the ' fExt{i} ' file.']);
        err = max(abs([sRead.Contacts.Z_m - sModel.Contacts.Z_m, sRead.ElecDiameter - sModel.ElecDiameter, sRead.ContactRadius - sModel.ContactRadius, sRead.ElecLength - sModel.ElecLength]));
        assert(err < 1e-15, sprintf('Positions changed after reading the %s file: %g m', fExt{i}, err));
        assert(max(abs(sRead.Contacts.Angle_deg - sModel.Contacts.Angle_deg)) < 1e-12, ['Angles changed after reading the ' fExt{i} ' file.']);
    end
    % Errors
    AssertError(@() channel_directional('ReadModel', bst_fullfile(ctx.TestDir, 'missing.json')), 'file not found');
    BadFile = bst_fullfile(ctx.TestDir, 'model_bad.mat');
    NotModel = 1; %#ok<NASGU>
    save(BadFile, 'NotModel');
    AssertError(@() channel_directional('ReadModel', BadFile), 'no variable "Model"');
end


%% ===== TEST: JSON EXAMPLE OF THE DOCUMENTATION =====
% File written by hand (the example of the header of channel_directional), not by SaveModel
function test_model_json_example(ctx)
    strJson = ['{"Model": "Example-9", "ElecDiameter": 0.0013, "ContactRadius": 0.00065, "ContactDiameter": 0.001,' 10 ...
               ' "Contacts": {"Index": [1,2,3,4,5,6,7,8,9],' 10 ...
               '              "Angle_deg": [0,120,240,0,120,240,0,120,240],' 10 ...
               '              "Z_m": [0.001,0.001,0.001,0.003,0.003,0.003,0.005,0.005,0.005]}}'];
    ModelFile = WriteText(bst_fullfile(ctx.TestDir, 'example9.json'), strJson);
    sModel = channel_directional('ReadModel', ModelFile);
    assert(strcmp(sModel.Model, 'Example-9') && (sModel.ElecDiameter == 0.0013) && (sModel.ContactRadius == 0.00065), 'Wrong sizes.');
    assert(isequal(sModel.Contacts.Index, 1:9), 'Wrong contact numbers.');
    assert(isequal(sModel.Contacts.Angle_deg, repmat([0 120 240], 1, 3)), 'Wrong angles.');
    assert(isequal(sModel.Contacts.Z_m, [0.001 0.001 0.001 0.003 0.003 0.003 0.005 0.005 0.005]), 'Wrong axial positions.');
end


%% ===== TEST: PLACEMENT CONVENTION =====
% Axis +z from the origin, roll 0: angle 0 along +x, angle 90 along +y (values computed by hand)
function test_place_convention(ctx)
    mm = 1e-3;
    sModel = GetTestModel();
    Channel = channel_directional('PlaceContacts', sModel, [0;0;0], [0;0;10]*mm, 0);
    LocRef = [0.4 0 1; 0.4 0 2; 0.4 0 3; 0 0.4 1.5; 0 0.4 2.5; 0 0.4 3.5; -0.4 0 1; -0.4 0 2; -0.4 0 3; 0 -0.4 1.5; 0 -0.4 2.5; 0 -0.4 3.5]' * mm;
    err = max(abs([Channel.Loc] - LocRef), [], 1);
    assert(max(err) < 1e-15, sprintf('Wrong contact positions: max error %g m.', max(err)));
    OrientRef = [1 0 0; 0 1 0; -1 0 0; 0 -1 0]';
    err = max(abs([Channel(1:3:12).Orient] - OrientRef), [], 1);
    assert(max(err) < 1e-15, 'Wrong normals.');
    % Roll 90 degrees: contact 1 along +y
    Channel = channel_directional('PlaceContacts', sModel, [0;0;0], [0;0;10]*mm, 90);
    assert(max(abs(Channel(1).Loc - [0; 0.4; 1]*mm)) < 1e-15, 'Roll 90 deg: contact 1 must be along +y.');
end


%% ===== TEST: OBLIQUE AXIS =====
% Every contact at ContactRadius from the axis, at its axial position, with a unit normal perpendicular to the axis
function test_place_oblique(ctx)
    mm = 1e-3;
    sModel = GetTestModel();
    Tip = [12; -20; 35]*mm;
    Entry = [40; -55; 70]*mm;
    [Channel, sElec, Info] = channel_directional('PlaceContacts', sModel, Tip, Entry, 30);
    Loc = [Channel.Loc];
    Orient = [Channel.Orient];
    u = Info.u;
    zAxis = u' * bsxfun(@minus, Loc, Tip);
    rAxis = sqrt(sum(bsxfun(@minus, Loc, bsxfun(@plus, Tip, u * zAxis)).^2, 1));
    errR = max(abs(rAxis - sModel.ContactRadius));
    errZ = max(abs(zAxis - sModel.Contacts.Z_m));
    errN = max(abs(sqrt(sum(Orient.^2, 1)) - 1));
    errP = max(abs(u' * Orient));
    assert(max([errR, errZ]) < 1e-15, sprintf('Contacts not on the shaft: radial error %g m, axial error %g m.', errR, errZ));
    assert(max([errN, errP]) < 1e-14, sprintf('Normals: |n|-1 = %g, n.u = %g.', errN, errP));
    % Contact = center + radius * normal
    errC = max(max(abs(Loc - bsxfun(@plus, Tip, u * zAxis) - sModel.ContactRadius * Orient)));
    assert(errC < 1e-15, 'Normals must point from the axis to the contacts.');
    % Shaft from the tip to the entry
    assert(max(max(abs(sElec.Loc - [Tip, Entry]))) < 1e-15, 'sElec.Loc must be [Tip, Entry].');
    % Option ContactRadius
    Channel2 = channel_directional('PlaceContacts', sModel, Tip, Entry, 30, struct('ContactRadius', 0.5*mm));
    zAxis2 = u' * bsxfun(@minus, [Channel2.Loc], Tip);
    rAxis2 = sqrt(sum(bsxfun(@minus, [Channel2.Loc], bsxfun(@plus, Tip, u * zAxis2)).^2, 1));
    assert(max(abs(rAxis2 - 0.5*mm)) < 1e-15, 'Option ContactRadius not applied.');
end


%% ===== TEST: ROLL =====
% 8 columns every 45 degrees, same axial positions: a roll of 45 degrees moves column k to column k+1
function test_place_roll(ctx)
    mm = 1e-3;
    sModel = GetTestModel();
    sModel.Contacts = channel_directional('LayoutFromRules', 0:45:315, 1*mm, 0.5*mm, 4);
    Tip = [5; 8; 40]*mm;
    Entry = [-20; 30; 75]*mm;
    Channel0  = channel_directional('PlaceContacts', sModel, Tip, Entry, 0);
    Channel45 = channel_directional('PlaceContacts', sModel, Tip, Entry, 45);
    Loc0  = reshape([Channel0.Loc],  3, 4, 8);
    Loc45 = reshape([Channel45.Loc], 3, 4, 8);
    err = max(max(max(abs(Loc45(:,:,1:7) - Loc0(:,:,2:8)))));
    assert(err < 1e-15, sprintf('Roll 45 deg: column k not at the position of column k+1 (error %g m).', err));
    err = max(max(abs(Loc45(:,:,8) - Loc0(:,:,1))));
    assert(err < 1e-15, 'Roll 45 deg: column 8 not at the position of column 1.');
    % Roll 360 = roll 0
    Channel360 = channel_directional('PlaceContacts', sModel, Tip, Entry, 360);
    assert(max(max(abs([Channel360.Loc] - [Channel0.Loc]))) < 1e-15, 'Roll 360 deg must give the same positions as roll 0.');
end


%% ===== TEST: FRAME =====
function test_place_frame(ctx)
    mm = 1e-3;
    % Axis along +x (the default reference direction): reference replaced, with a warning
    [u, e1, e2, Info] = channel_directional('GetFrame', [0;0;0], [10;0;0]*mm, [1;0;0]);
    assert(~isempty(Info.Warnings) && isequal(Info.RefDirUsed, [0;0;1]), 'Axis along x: the reference direction must be +z.');
    assert(max(abs([u'*e1, u'*e2, e1'*e2, norm(e1)-1, norm(e2)-1])) < 1e-15, 'The frame is not orthonormal.');
    assert(det([e1, e2, u]) > 0, 'The frame must be right-handed.');
    % Both sides of the 8-degree limit, in the xy plane
    [u, e1, e2, Info] = channel_directional('GetFrame', [0;0;0], [cosd(7.9);sind(7.9);0]*10*mm, [1;0;0]);
    assert(~isempty(Info.Warnings) && isequal(Info.RefDirUsed, [0;0;1]), '7.9 deg from x: the reference direction must be +z.');
    [u, e1, e2, Info] = channel_directional('GetFrame', [0;0;0], [cosd(8.1);sind(8.1);0]*10*mm, [1;0;0]);
    assert(isempty(Info.Warnings) && isequal(Info.RefDirUsed, [1;0;0]), '8.1 deg from x: the reference direction must stay +x.');
    % Oblique axis: no warning, e1 = reference direction projected on the plane normal to the axis
    [u, e1, e2, Info] = channel_directional('GetFrame', [0;0;0], [10;10;20]*mm, [1;0;0]);
    assert(isempty(Info.Warnings), 'Oblique axis: no warning expected.');
    assert((abs(e1' * cross(u, [1;0;0])) < 1e-15) && (e1(1) > 0), 'e1 must be the reference direction projected on the plane normal to the axis.');
    % Other reference direction
    [u, e1] = channel_directional('GetFrame', [0;0;0], [10;0;0]*mm, [0;1;0]);
    assert(max(abs(e1 - [0;1;0])) < 1e-15, 'RefDir = +y: e1 must be +y.');
    % Errors
    AssertError(@() channel_directional('GetFrame', [0;0;0], [10;10;20], [1;0;0]), 'must be in meters');
    AssertError(@() channel_directional('GetFrame', [0;0;0]*mm, [0;0;0]*mm, [1;0;0]), 'different points');
    AssertError(@() channel_directional('GetFrame', [0;0;0], [0;0;10]*mm, [0;0;0]), 'non-zero vector');
    AssertError(@() channel_directional('GetFrame', [0;NaN;0], [0;0;10]*mm, [1;0;0]), 'finite values');
end


%% ===== TEST: INVALID PLACEMENT =====
function test_place_inputs(ctx)
    mm = 1e-3;
    sModel = GetTestModel();
    AssertError(@() channel_directional('PlaceContacts', sModel, [0;0;0], [0;0;10]*mm, NaN), 'Roll must be a finite value');
    AssertError(@() channel_directional('PlaceContacts', sModel, [0;0;0], [0;0;10]*mm, [0 1]), 'Roll must be a finite value');
    AssertError(@() channel_directional('PlaceContacts', sModel, [0;0;0], [0;0;10]*mm, 0, struct('ElecName', '')), 'electrode name is empty');
    AssertError(@() channel_directional('PlaceContacts', sModel, [0;0;0], [0;0;10]*mm, 0, struct('ContactRadius', -1)), 'ContactRadius');
    AssertError(@() channel_directional('PlaceContacts', sModel, [0;0;0], [0;0;10]*mm, 0, struct('ShaftLength', Inf)), 'ShaftLength');
end


%% ===== TEST: BRAINSTORM STRUCTURES =====
% Same fields as the Brainstorm templates, names <ElecName><Index>, electrode properties
function test_place_structures(ctx)
    mm = 1e-3;
    sModel = GetTestModel();
    [Channel, sElec, Info] = channel_directional('PlaceContacts', sModel, [0;0;0], [0;0;10]*mm, 0, struct('ElecName', 'B'));
    assert(isequal(fieldnames(Channel), fieldnames(db_template('channeldesc'))), 'Channel: fields different from db_template(''channeldesc'').');
    assert(isequal(fieldnames(sElec), fieldnames(db_template('intraelectrode'))), 'sElec: fields different from db_template(''intraelectrode'').');
    assert(isequal({Channel.Name}, arrayfun(@(i) sprintf('B%d', i), 1:12, 'UniformOutput', 0)), 'Wrong channel names.');
    assert(all(strcmp({Channel.Type}, 'SEEG')) && all(strcmp({Channel.Group}, 'B')), 'Wrong channel type or group.');
    assert(strcmp(sElec.Name, 'B') && strcmp(sElec.Model, sModel.Model) && (sElec.ContactNumber == 12), 'Wrong electrode properties.');
    assert(abs(sElec.ContactSpacing - 0.5*mm) < 1e-15, 'ContactSpacing must be the smallest axial distance (0.5 mm).');
    assert(abs(sElec.ElecLength - 10*mm) < 1e-15, 'ElecLength must be |Entry-Tip|.');
    % Contacts outside of the shaft: warning
    [Channel, sElec, Info] = channel_directional('PlaceContacts', sModel, [0;0;0], [0;0;2]*mm, 0);
    assert(~isempty(Info.Warnings), 'Contacts outside of the shaft: warning expected.');
end


%% ===== TEST: SHAFT CLOSED AND OUTWARD =====
% Every edge shared by two faces, signed volume = volume of the prism with nSides facets
function test_shaft_closed(ctx)
    mm = 1e-3;
    sModel = GetTestModel();
    Tip = [12; -20; 35]*mm;
    Entry = [40; -55; 70]*mm;
    nSides = [8, 32];
    for i = 1:length(nSides)
        sSurf = channel_directional('CreateShaft', sModel, Tip, Entry, struct('NSides', nSides(i)));
        assert(isequal(fieldnames(sSurf), fieldnames(db_template('surfacemat'))), 'Fields different from db_template(''surfacemat'').');
        AssertClosed(sSurf);
        R = sModel.ElecDiameter / 2;
        VolRef = nSides(i) / 2 * R^2 * sin(2*pi/nSides(i)) * norm(Entry - Tip);
        Vol = SignedVolume(sSurf);
        assert(abs(Vol / VolRef - 1) < 1e-9, sprintf('NSides=%d: signed volume %g m3, expected %g m3 (outward normals).', nSides(i), Vol, VolRef));
    end
end


%% ===== TEST: CONE TIP =====
% Cone below the model origin: apex at -TipLength, contacts measured from the base of the cone
function test_shaft_cone(ctx)
    mm = 1e-3;
    sModel = GetTestModel();
    sModel.TipShape = 'cone';
    sModel.TipLength = 0.7*mm;
    nSides = 32;
    Tip = [5; 8; 40]*mm;
    Entry = [-20; 30; 75]*mm;
    u = (Entry - Tip) / norm(Entry - Tip);
    sSurf = channel_directional('CreateShaft', sModel, Tip, Entry, struct('NSides', nSides));
    AssertClosed(sSurf);
    R = sModel.ElecDiameter / 2;
    Area = nSides / 2 * R^2 * sin(2*pi/nSides);
    VolRef = Area * norm(Entry - Tip) + Area * sModel.TipLength / 3;
    assert(abs(SignedVolume(sSurf) / VolRef - 1) < 1e-9, 'Cone tip: wrong volume.');
    % Absolute positions: apex, base of the cone (= model origin = Tip), first contact
    assert(max(abs(sSurf.Vertices(end,:)' - (Tip - sModel.TipLength * u))) < 1e-15, 'The apex of the cone must be at Tip - TipLength*u.');
    zAxis = u' * bsxfun(@minus, sSurf.Vertices(1:nSides,:)', Tip);
    assert(max(abs(zAxis)) < 1e-15, 'The first ring of the cylinder (base of the cone) must be at the model origin.');
    Channel = channel_directional('PlaceContacts', sModel, Tip, Entry, 0);
    zContact = u' * (Channel(1).Loc - Tip);
    assert(abs(zContact - sModel.Contacts.Z_m(1)) < 1e-15, 'Contacts must be measured from the base of the cone.');
end


%% ===== TEST: SHAFT POSITION =====
% Vertices of the side at ElecDiameter/2 from the axis, between the tip and the entry
function test_shaft_position(ctx)
    mm = 1e-3;
    sModel = GetTestModel();
    Tip = [5; 8; 40]*mm;
    Entry = [-20; 30; 75]*mm;
    sSurf = channel_directional('CreateShaft', sModel, Tip, Entry);
    [u, e1] = channel_directional('GetFrame', Tip, Entry, [1;0;0]);
    V = bsxfun(@minus, sSurf.Vertices(1:end-2,:)', Tip);
    zAxis = u' * V;
    rAxis = sqrt(sum((V - u * zAxis).^2, 1));
    assert(max(abs(rAxis - sModel.ElecDiameter/2)) < 1e-15, 'Side vertices not at ElecDiameter/2 from the axis.');
    assert((min(zAxis) > -1e-15) && (max(zAxis) - norm(Entry - Tip) < 1e-15), 'Side vertices outside of the segment tip-entry.');
    % First vertex at angle 0 (direction e1)
    assert(max(abs(sSurf.Vertices(1,:)' - (Tip + sModel.ElecDiameter/2 * e1))) < 1e-15, 'First vertex must be at angle 0.');
    % Option ShaftLength
    sSurf = channel_directional('CreateShaft', sModel, Tip, Entry, struct('ShaftLength', 20*mm));
    zAxis = u' * bsxfun(@minus, sSurf.Vertices', Tip);
    assert(abs(max(zAxis) - 20*mm) < 1e-15, 'Option ShaftLength not applied.');
end


%% ===== TEST: INVALID SHAFT OPTIONS =====
function test_shaft_inputs(ctx)
    mm = 1e-3;
    sModel = GetTestModel();
    AssertError(@() channel_directional('CreateShaft', sModel, [0;0;0], [0;0;10]*mm, struct('NSides', 4)), 'NSides');
    AssertError(@() channel_directional('CreateShaft', sModel, [0;0;0], [0;0;10]*mm, struct('NSides', 7.5)), 'NSides');
    AssertError(@() channel_directional('CreateShaft', sModel, [0;0;0], [0;0;10]*mm, struct('ShaftLength', -1)), 'ShaftLength');
    AssertError(@() channel_directional('CreateShaft', sModel, [0;0;0], [0;0;100]*mm, struct('NSides', 1000)), 'maximum 1e6');
end


%% ===== TEST: ADD TO DATABASE =====
% New study: channel file and shaft surface saved, read again from the disk: nothing changed
function test_db_add(ctx)
    mm = 1e-3;
    sModel = GetTestModel();
    Tip = [12; -20; 35]*mm;
    Entry = [40; -55; 70]*mm;
    [iStudy, iSubject] = CreateStudy('Sub01', 'implantation');
    [ChannelFile, ShaftFile, Info] = channel_directional('AddToStudy', iStudy, sModel, Tip, Entry, 30, struct('ElecName', 'B'));
    [Channel, sElec] = channel_directional('PlaceContacts', sModel, Tip, Entry, 30, struct('ElecName', 'B'));
    sSurf = channel_directional('CreateShaft', sModel, Tip, Entry, struct('ElecName', 'B'));
    % Read again from the disk
    db_reload_studies(iStudy);
    db_reload_subjects(iSubject);
    sStudy = bst_get('Study', iStudy);
    assert(strcmp(file_win2unix(sStudy.Channel(1).FileName), file_win2unix(ChannelFile)), 'Channel file not registered in the study.');
    ChannelMat = in_bst_channel(ChannelFile);
    assert(isequal({ChannelMat.Channel.Name}, {Channel.Name}), 'Channel names or order changed.');
    assert(max(max(abs([ChannelMat.Channel.Loc] - [Channel.Loc]))) < 1e-15, 'Contact positions changed.');
    assert(max(max(abs([ChannelMat.Channel.Orient] - [Channel.Orient]))) < 1e-15, 'Contact normals changed.');
    assert((length(ChannelMat.IntraElectrodes) == 1) && strcmp(ChannelMat.IntraElectrodes(1).Name, 'B') && isequal(ChannelMat.IntraElectrodes(1).Loc, sElec.Loc), ...
        'IntraElectrodes not saved.');
    assert(strcmp(ChannelMat.Comment, 'SEEG (12)'), ['Wrong comment of the channel file: ' ChannelMat.Comment]);
    assert(~isempty(strfind(ChannelMat.History{end,3}, 'angle 0 from [1;0;0]')), 'The reference direction is not in the history.');
    % Shaft surface
    sSubject = bst_get('Subject', iSubject);
    assert(any(strcmp(cellfun(@file_win2unix, {sSubject.Surface.FileName}, 'UniformOutput', 0), file_win2unix(ShaftFile))), 'Shaft surface not registered in the subject.');
    sSurfRead = in_tess_bst(ShaftFile);
    assert(isequal(sSurfRead.Faces, sSurf.Faces) && (max(abs(sSurfRead.Vertices(:) - sSurf.Vertices(:))) < 1e-15), 'Shaft surface changed.');
end


%% ===== TEST: SECOND ELECTRODE =====
% Second electrode added to the same study: the first one is not changed
function test_db_second_electrode(ctx)
    mm = 1e-3;
    sModel = GetTestModel();
    [iStudy, iSubject] = CreateStudy('Sub02', 'implantation');
    ChannelFile = channel_directional('AddToStudy', iStudy, sModel, [12; -20; 35]*mm, [40; -55; 70]*mm, 0, struct('ElecName', 'B'));
    ChannelMat1 = in_bst_channel(ChannelFile);
    ChannelFile2 = channel_directional('AddToStudy', iStudy, sModel, [-10; 5; 30]*mm, [-30; 10; 60]*mm, 0, struct('ElecName', 'C'));
    assert(strcmp(ChannelFile, ChannelFile2), 'The second electrode must be saved in the same channel file.');
    ChannelMat2 = in_bst_channel(ChannelFile);
    assert(length(ChannelMat2.Channel) == 24, 'Expected 24 channels.');
    assert(isequal(ChannelMat2.Channel(1:12), ChannelMat1.Channel), 'The channels of the first electrode changed.');
    assert(isequal(ChannelMat2.IntraElectrodes(1), ChannelMat1.IntraElectrodes(1)), 'The first electrode changed.');
    assert(strcmp(ChannelMat2.Comment, 'SEEG (24)'), ['Wrong comment of the channel file: ' ChannelMat2.Comment]);
    % Colors of the iEEG panel, in order
    ColorTable = panel_ieeg('GetElectrodeColorTable');
    assert(isequal(ChannelMat2.IntraElectrodes(1).Color, ColorTable(1,:)) && isequal(ChannelMat2.IntraElectrodes(2).Color, ColorTable(2,:)), 'Wrong colors.');
    % Two shaft surfaces
    sSubject = bst_get('Subject', iSubject);
    assert(length(sSubject.Surface) == 2, 'Expected two shaft surfaces.');
end


%% ===== TEST: EXISTING CHANNEL FILE =====
% Channel file with another name than the one db_set_channel would give: same file updated, no second file
function test_db_existing_file(ctx)
    mm = 1e-3;
    [iStudy, iSubject] = CreateStudy('Sub03', 'implantation');
    sStudy = bst_get('Study', iStudy);
    % Existing file with one EEG channel, saved with a custom name
    ChannelMat = db_template('channelmat');
    ChannelMat.Comment = 'Custom';
    ChannelMat.Channel = db_template('channeldesc');
    ChannelMat.Channel.Name = 'Cz';
    ChannelMat.Channel.Type = 'EEG';
    ChannelMat.Channel.Loc = [0; 0; 0.1];
    StudyDir = bst_fileparts(file_fullpath(sStudy.FileName));
    bst_save(bst_fullfile(StudyDir, 'channel_custom.mat'), ChannelMat, 'v7');
    db_reload_studies(iStudy);
    sStudy = bst_get('Study', iStudy);
    OldFile = sStudy.Channel(1).FileName;
    ChannelFile = channel_directional('AddToStudy', iStudy, GetTestModel(), [12; -20; 35]*mm, [40; -55; 70]*mm, 0, struct('ElecName', 'B', 'AddShaft', 0));
    assert(strcmp(file_win2unix(ChannelFile), file_win2unix(OldFile)), 'The existing channel file must keep its name.');
    ChannelFiles = dir(bst_fullfile(StudyDir, 'channel*.mat'));
    assert(length(ChannelFiles) == 1, sprintf('Expected one channel file in the folder, found %d.', length(ChannelFiles)));
    ChannelMat = in_bst_channel(ChannelFile);
    assert((length(ChannelMat.Channel) == 13) && strcmp(ChannelMat.Channel(1).Name, 'Cz'), 'The existing channel was not kept.');
    assert(strcmp(ChannelMat.Comment, 'Custom (13)'), ['Wrong comment of the channel file: ' ChannelMat.Comment]);
end


%% ===== TEST: REFUSED CASES =====
% Same names (any case), study with recordings, SSP projectors: error, and the channel file is not changed
function test_db_refuse(ctx)
    mm = 1e-3;
    sModel = GetTestModel();
    Tip = [12; -20; 35]*mm;
    Entry = [40; -55; 70]*mm;
    iStudy = CreateStudy('Sub04', 'implantation');
    ChannelFile = channel_directional('AddToStudy', iStudy, sModel, Tip, Entry, 0, struct('ElecName', 'B', 'AddShaft', 0));
    ChannelMat = in_bst_channel(ChannelFile);
    FileBefore = load(file_fullpath(ChannelFile));
    AssertError(@() channel_directional('AddToStudy', iStudy, sModel, Tip, Entry, 0, struct('ElecName', 'B', 'AddShaft', 0)), 'Electrode "B" already exists');
    AssertError(@() channel_directional('AddToStudy', iStudy, sModel, Tip, Entry, 0, struct('ElecName', 'b', 'AddShaft', 0)), 'Electrode "b" already exists');
    % Channel "B1" exists, electrode "B" renamed "X" in the file (electrode and group of the channels)
    ChannelMat.IntraElectrodes(1).Name = 'X';
    [ChannelMat.Channel.Group] = deal('X');
    bst_save(file_fullpath(ChannelFile), ChannelMat, 'v7');
    AssertError(@() channel_directional('AddToStudy', iStudy, sModel, Tip, Entry, 0, struct('ElecName', 'b', 'AddShaft', 0)), 'Channel "b1" already exists');
    FileBefore = load(file_fullpath(ChannelFile));
    % SSP projectors
    ChannelMatProj = ChannelMat;
    ChannelMatProj.Projector = db_template('projector');
    bst_save(file_fullpath(ChannelFile), ChannelMatProj, 'v7');
    AssertError(@() channel_directional('AddToStudy', iStudy, sModel, Tip, Entry, 0, struct('ElecName', 'C', 'AddShaft', 0)), 'SSP projectors');
    bst_save(file_fullpath(ChannelFile), ChannelMat, 'v7');
    % Study with recordings and a channel file: refused, channel file not changed
    iStudyData = CreateStudy('Sub04', 'recordings');
    ChannelFileData = channel_directional('AddToStudy', iStudyData, sModel, Tip, Entry, 0, struct('ElecName', 'B', 'AddShaft', 0));
    DataBefore = load(file_fullpath(ChannelFileData));
    sData = db_template('datamat');
    sData.F = zeros(12, 10);
    sData.Time = (0:9) / 1000;
    sData.ChannelFlag = ones(12, 1);
    sData.Comment = 'test';
    db_add(iStudyData, sData);
    AssertError(@() channel_directional('AddToStudy', iStudyData, sModel, Tip, Entry, 0, struct('ElecName', 'C')), 'contains recordings');
    assert(isequaln(DataBefore, load(file_fullpath(ChannelFileData))), 'The channel file of the study with recordings changed.');
end


%% ===== TEST: NO PARTIAL ADDITION =====
% Invalid shaft options or invalid placement: error before any file is written
function test_db_no_partial_add(ctx)
    mm = 1e-3;
    sModel = GetTestModel();
    [iStudy, iSubject] = CreateStudy('Sub05', 'implantation');
    AssertError(@() channel_directional('AddToStudy', iStudy, sModel, [12; -20; 35]*mm, [40; -55; 70]*mm, 0, struct('ElecName', 'B', 'NSides', 7)), 'NSides');
    AssertError(@() channel_directional('AddToStudy', iStudy, sModel, [12; -20; 35]*mm, [40; -55; 70]*mm, NaN, struct('ElecName', 'B')), 'Roll must be a finite value');
    AssertError(@() channel_directional('AddToStudy', iStudy, sModel, [12; -20; 35]*mm, [12; -20; 35]*mm, 0, struct('ElecName', 'B')), 'different points');
    sStudy = bst_get('Study', iStudy);
    sSubject = bst_get('Subject', iSubject);
    assert(isempty(sStudy.Channel) && isempty(sSubject.Surface), 'A file was saved before the error.');
    % The same call with valid options works
    channel_directional('AddToStudy', iStudy, sModel, [12; -20; 35]*mm, [40; -55; 70]*mm, 0, struct('ElecName', 'B', 'NSides', 8));
end


%% ===== TEST: SHARED CHANNEL FILE =====
% Subject with one channel file for all its folders: refused, no file written
function test_db_shared_channel(ctx)
    mm = 1e-3;
    [sSubject, iSubject] = db_add_subject('Sub06', [], 0, 1);
    iStudy = db_add_condition('Sub06', 'implantation', 0);
    AssertError(@() channel_directional('AddToStudy', iStudy, GetTestModel(), [12; -20; 35]*mm, [40; -55; 70]*mm, 0, struct('ElecName', 'B')), 'shared by all its folders');
    sStudy = bst_get('Study', iStudy);
    [sDefStudy, iDefStudy] = bst_get('DefaultStudy', iSubject);
    assert(isempty(sStudy.Channel) && (isempty(sDefStudy) || isempty(sDefStudy.Channel)), 'A channel file was saved.');
end


%% ===== TEST: DEFAULT ANATOMY =====
% Subject with the default anatomy: contacts added, shaft surface not added, warning returned
function test_db_default_anat(ctx)
    mm = 1e-3;
    db_add_subject('Sub07', [], 1, 0);
    iStudy = db_add_condition('Sub07', 'implantation', 0);
    [ChannelFile, ShaftFile, Info] = channel_directional('AddToStudy', iStudy, GetTestModel(), [12; -20; 35]*mm, [40; -55; 70]*mm, 0);
    assert(~isempty(ChannelFile) && isempty(ShaftFile), 'Default anatomy: the shaft surface must not be added.');
    assert(any(~cellfun(@isempty, strfind(Info.Warnings, 'default anatomy'))), 'Default anatomy: warning expected.');
    sDefSubject = bst_get('Subject', 0);
    assert(~any(strncmp({sDefSubject.Surface.Comment}, 'shaft_', 6)), 'A shaft surface was added to the default anatomy.');
end


%% ===== TEST: DIRECTIONAL ELECTRODE DETECTED BY THE iEEG PANEL =====
function test_panel_is_directional(ctx)
    mm = 1e-3;
    [Channel, sElec] = channel_directional('PlaceContacts', GetTestModel(), [12; -20; 35]*mm, [40; -55; 70]*mm, 0);
    assert(channel_directional('IsDirectional', Channel, sElec) == 1, 'Directional electrode not detected.');
    % Ring electrode: no Orient
    ChannelRing = Channel;
    [ChannelRing.Orient] = deal([]);
    assert(channel_directional('IsDirectional', ChannelRing, sElec) == 0, 'Contacts without Orient: not directional.');
    % Orient along the axis
    ChannelAxis = Channel;
    u = (sElec.Loc(:,2) - sElec.Loc(:,1)) / norm(sElec.Loc(:,2) - sElec.Loc(:,1));
    [ChannelAxis.Orient] = deal(u);
    assert(channel_directional('IsDirectional', ChannelAxis, sElec) == 0, 'Orient along the axis: not directional.');
    % One contact without Orient
    ChannelMixed = Channel;
    ChannelMixed(3).Orient = [];
    assert(channel_directional('IsDirectional', ChannelMixed, sElec) == 0, 'One contact without Orient: not directional.');
    % The guard of AlignContacts is in panel_ieeg, called by the menus of the panel
    strPanel = fileread(which('panel_ieeg'));
    assert(~isempty(strfind(strPanel, 'channel_directional(''IsDirectional''')), 'panel_ieeg>AlignContacts does not call IsDirectional.');
end


%% ===== TEST: PROCESS =====
% Process "Add directional depth electrode" (millimeters) gives the same contacts as PlaceContacts (meters)
function test_process_add(ctx)
    mm = 1e-3;
    sModel = GetTestModel();
    ModelFile = bst_fullfile(ctx.TestDir, 'model_process.json');
    channel_directional('SaveModel', ModelFile, sModel);
    [sSubject, iSubject] = db_add_subject('Sub10', [], 0, 0);
    sOut = bst_process('CallProcess', 'process_channel_directional', [], [], ...
        'subjectname', 'Sub10', ...
        'condition',   'Implantation', ...
        'modelfile',   {ModelFile, 'DIRECTIONAL'}, ...
        'elecname',    'B', ...
        'tip',         [12, -20, 35], ...
        'entry',       [40, -55, 70], ...
        'roll',        30, ...
        'refdir',      1, ...
        'addshaft',    1);
    assert(~isempty(sOut), 'The process returned an error.');
    sStudy = bst_get('StudyWithCondition', 'Sub10/Implantation');
    assert(~isempty(sStudy) && ~isempty(sStudy.Channel), 'Folder or channel file not created.');
    ChannelMat = in_bst_channel(sStudy.Channel(1).FileName);
    Channel = channel_directional('PlaceContacts', sModel, [12; -20; 35]*mm, [40; -55; 70]*mm, 30, struct('ElecName', 'B'));
    assert(isequal({ChannelMat.Channel.Name}, {Channel.Name}), 'Wrong channel names.');
    assert(max(max(abs([ChannelMat.Channel.Loc] - [Channel.Loc]))) < 1e-15, 'Contact positions different from PlaceContacts.');
    sSubject = bst_get('Subject', iSubject);
    assert(length(sSubject.Surface) == 1, 'Shaft surface not added.');
    % Second electrode in the same folder, without shaft
    sOut = bst_process('CallProcess', 'process_channel_directional', [], [], ...
        'subjectname', 'Sub10', ...
        'condition',   'Implantation', ...
        'modelfile',   {ModelFile, 'DIRECTIONAL'}, ...
        'elecname',    'C', ...
        'tip',         [-10, 5, 30], ...
        'entry',       [-30, 10, 60], ...
        'roll',        0, ...
        'addshaft',    0);
    assert(~isempty(sOut), 'The process returned an error (second electrode).');
    ChannelMat = in_bst_channel(sStudy.Channel(1).FileName);
    assert((length(ChannelMat.Channel) == 24) && (length(ChannelMat.IntraElectrodes) == 2), 'Second electrode not added.');
    sSubject = bst_get('Subject', iSubject);
    assert(length(sSubject.Surface) == 1, 'Option addshaft=0 not applied.');
end


%% ===== TEST: PROCESS, REFERENCE DIRECTION =====
% Option "Angle 0": superior (+z) gives the same contacts as PlaceContacts with RefDir = [0;0;1]
function test_process_refdir(ctx)
    mm = 1e-3;
    sModel = GetTestModel();
    ModelFile = bst_fullfile(ctx.TestDir, 'model_refdir.json');
    channel_directional('SaveModel', ModelFile, sModel);
    db_add_subject('Sub11', [], 0, 0);
    sOut = bst_process('CallProcess', 'process_channel_directional', [], [], ...
        'subjectname', 'Sub11', 'condition', 'Implantation', 'modelfile', {ModelFile, 'DIRECTIONAL'}, 'elecname', 'B', ...
        'tip', [12, -20, 35], 'entry', [40, -55, 70], 'roll', 0, 'refdir', 3, 'addshaft', 0);
    assert(~isempty(sOut), 'The process returned an error.');
    sStudy = bst_get('StudyWithCondition', 'Sub11/Implantation');
    ChannelMat = in_bst_channel(sStudy.Channel(1).FileName);
    Channel = channel_directional('PlaceContacts', sModel, [12; -20; 35]*mm, [40; -55; 70]*mm, 0, struct('RefDir', [0;0;1]));
    assert(max(max(abs([ChannelMat.Channel.Loc] - [Channel.Loc]))) < 1e-15, 'Option refdir=superior not applied.');
end


%% ===== TEST: PROCESS ERRORS =====
% Errors are reported, nothing is added, no folder is created
function test_process_errors(ctx)
    ModelFile = bst_fullfile(ctx.TestDir, 'model_process_errors.json');
    channel_directional('SaveModel', ModelFile, GetTestModel());
    db_add_subject('Sub12', [], 0, 0);
    Args = {'subjectname', 'Sub12', 'condition', 'Implantation', 'modelfile', {ModelFile, 'DIRECTIONAL'}, ...
            'elecname', 'B', 'tip', [12, -20, 35], 'entry', [40, -55, 70], 'roll', 0, 'refdir', 1, 'addshaft', 0};
    % Subject does not exist
    ArgsBad = Args;  ArgsBad{2} = 'SubjectNotFound';
    sOut = bst_process('CallProcess', 'process_channel_directional', [], [], ArgsBad{:});
    assert(isempty(sOut) && isempty(bst_get('Subject', 'SubjectNotFound')), 'Subject not found: error expected.');
    % Model file does not exist, tip = entry, empty name: no folder created
    ArgsBad = Args;  ArgsBad{6} = {bst_fullfile(ctx.TestDir, 'missing.json'), 'DIRECTIONAL'};
    sOut = bst_process('CallProcess', 'process_channel_directional', [], [], ArgsBad{:});
    assert(isempty(sOut) && isempty(bst_get('StudyWithCondition', 'Sub12/Implantation')), 'Missing model file: error expected, no folder created.');
    ArgsBad = Args;  ArgsBad{12} = [12, -20, 35];
    sOut = bst_process('CallProcess', 'process_channel_directional', [], [], ArgsBad{:});
    assert(isempty(sOut) && isempty(bst_get('StudyWithCondition', 'Sub12/Implantation')), 'Tip = entry: error expected, no folder created.');
    ArgsBad = Args;  ArgsBad{8} = '  ';
    sOut = bst_process('CallProcess', 'process_channel_directional', [], [], ArgsBad{:});
    assert(isempty(sOut) && isempty(bst_get('StudyWithCondition', 'Sub12/Implantation')), 'Empty name: error expected, no folder created.');
    % Same electrode twice: second call refused
    sOut = bst_process('CallProcess', 'process_channel_directional', [], [], Args{:});
    assert(~isempty(sOut), 'First call: no error expected.');
    sOut = bst_process('CallProcess', 'process_channel_directional', [], [], Args{:});
    assert(isempty(sOut), 'Same electrode name: error expected.');
    sStudy = bst_get('StudyWithCondition', 'Sub12/Implantation');
    ChannelMat = in_bst_channel(sStudy.Channel(1).FileName);
    assert(length(ChannelMat.Channel) == 12, 'The channel file changed after a refused call.');
end


%% ===== HELPERS =====
% Small model: 4 columns every 90 degrees, 3 contacts per column, pitch 1 mm, odd columns 0.5 mm higher
function sModel = GetTestModel()
    mm = 1e-3;
    sModel.Model           = 'TestDirectional12';
    sModel.ElecDiameter    = 0.8*mm;
    sModel.ContactRadius   = 0.4*mm;
    sModel.ContactDiameter = 0.12*mm;
    sModel.Contacts        = channel_directional('LayoutFromRules', [0 90 180 270], [1 1.5 1 1.5]*mm, 1*mm, 3);
end

% Write a text file
function FileName = WriteText(FileName, strText)
    fid = fopen(FileName, 'w');
    fwrite(fid, strText);
    fclose(fid);
end

function AssertError(fcn, strExpected)
    try
        fcn();
    catch e
        assert(~isempty(strfind(e.message, strExpected)), ['Unexpected error message: ' e.message]);
        return;
    end
    error(['No error raised (expected: "' strExpected '").']);
end

% Closed surface: every edge is shared by exactly two faces, with opposite directions
function AssertClosed(sSurf)
    F = sSurf.Faces;
    Edges = [F(:,[1 2]); F(:,[2 3]); F(:,[3 1])];
    assert(size(unique(Edges, 'rows'), 1) == size(Edges, 1), 'An edge is used twice in the same direction (faces not consistently oriented).');
    assert(isequal(sortrows(Edges), sortrows(Edges(:,[2 1]))), 'The surface is not closed.');
end

% Signed volume of a closed surface (positive for outward normals)
function Vol = SignedVolume(sSurf)
    V = sSurf.Vertices;
    F = sSurf.Faces;
    Vol = sum(dot(V(F(:,1),:), cross(V(F(:,2),:), V(F(:,3),:), 2), 2)) / 6;
end

% New subject with its own anatomy, and a new folder
function [iStudy, iSubject] = CreateStudy(SubjectName, Condition)
    [sSubject, iSubject] = bst_get('Subject', SubjectName);
    if isempty(sSubject)
        [sSubject, iSubject] = db_add_subject(SubjectName, [], 0, 0);
    end
    iStudy = db_add_condition(SubjectName, Condition, 0);
end
