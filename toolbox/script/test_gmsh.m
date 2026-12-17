function test_gmsh(TestDir, TestNames)
% TEST_GMSH: Unit and integration tests for the gmsh mesh generation plugin.
%
% USAGE:  test_gmsh(TestDir, TestNames='all')
%
% INPUTS:
%    - TestDir   : Folder where the test database is created, in sub-folder "brainstorm_db_test_gmsh"
%                  (deleted and re-created at each run, only if it was created by test_gmsh)
%    - TestNames : Name or cell array of names of tests to run (without the "test_" prefix), or 'all'
%
% EXAMPLE (headless):
%    matlab -batch "cd('C:/dev/brainstorm3'); addpath('toolbox/script'); test_gmsh('C:/tmp/bst_test_gmsh', 'all')"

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
% Prepare test folders
if ~isfolder(TestDir)
    mkdir(TestDir);
end
BrainstormHomeDir = fileparts(fileparts(fileparts(which(mfilename))));
BrainstormDbDir = PrepareDbDir(TestDir);
% Start Brainstorm without GUI, if it is not already running
% The user preferences (brainstorm.mat: database folder, list of protocols) are restored at the end
isStarted = ~brainstorm('status');
if isStarted
    UserDbFile = bst_fullfile(bst_get('BrainstormUserDir'), 'brainstorm.mat');
    BackupDbFile = bst_fullfile(TestDir, 'brainstorm_user_backup.mat');
    if file_exist(UserDbFile)
        copyfile(UserDbFile, BackupDbFile, 'f');
    end
    bst_startup(BrainstormHomeDir, -1, BrainstormDbDir);
end
% Create test protocol (an existing protocol with the same name is deleted only if it is in the test folder)
ProtocolName = 'TestGmsh';
if ~IsTestProtocol(ProtocolName, BrainstormDbDir)
    error(['A protocol "' ProtocolName '" exists outside of the test folder: rename it before running the tests.']);
end
gui_brainstorm('DeleteProtocol', ProtocolName);
gui_brainstorm('CreateProtocol', ProtocolName, 0, 0, BrainstormDbDir);
if isStarted
    cleanUser = onCleanup(@() RestoreUserPreferences(UserDbFile, BackupDbFile));
else
    cleanUser = onCleanup(@() gui_brainstorm('DeleteProtocol', ProtocolName));
end

%% ===== RUN TESTS =====
ctx.TestDir = TestDir;
isFailed = false(1, length(TestNames));
for iTest = 1:length(TestNames)
    try
        feval(['test_' TestNames{iTest}], ctx);
        fprintf('PASS %s\n', TestNames{iTest});
    catch e
        isFailed(iTest) = 1;
        fprintf('FAIL %s: %s\n', TestNames{iTest}, e.message);
        for iStack = 1:min(length(e.stack), 5)
            fprintf('       at %s (line %d)\n', e.stack(iStack).name, e.stack(iStack).line);
        end
    end
end
fprintf('\ntest_gmsh: %d passed, %d failed\n', nnz(~isFailed), nnz(isFailed));
if any(isFailed)
    error('test_gmsh: %d test(s) failed: %s', nnz(isFailed), strjoin(TestNames(isFailed), ', '));
end
end


%% ===== PREPARE DATABASE FOLDER =====
% Creates an empty folder TestDir/brainstorm_db_test_gmsh for the test database
% An existing folder is deleted only if it contains the marker file created by this function
function DbDir = PrepareDbDir(TestDir)
    DbDir = fullfile(TestDir, 'brainstorm_db_test_gmsh');
    MarkerFile = fullfile(DbDir, 'test_gmsh_database.txt');
    if isfolder(DbDir)
        if ~exist(MarkerFile, 'file')
            error(['Folder not created by test_gmsh, it is not deleted: ' DbDir 10 'Select another test folder.']);
        end
        rmdir(DbDir, 's');
    end
    mkdir(DbDir);
    fid = fopen(MarkerFile, 'w');
    fprintf(fid, 'Temporary database created by test_gmsh.m: deleted at the next run.\n');
    fclose(fid);
end

%% ===== IS TEST PROTOCOL =====
% Returns 1 if the protocol does not exist or if its folders are inside the test database folder
function isTest = IsTestProtocol(ProtocolName, DbDir)
    isTest = 1;
    iProtocol = bst_get('Protocol', ProtocolName);
    if isempty(iProtocol)
        return;
    end
    sProtocol = GetProtocolInfo(iProtocol);
    DbDir = file_win2unix(GetCanonicalPath(DbDir));
    ProtDirs = {file_win2unix(sProtocol.SUBJECTS), file_win2unix(sProtocol.STUDIES)};
    isTest = all(strncmpi(ProtDirs, [DbDir '/'], length(DbDir) + 1));
end

%% ===== GET PROTOCOL INFO =====
function sProtocol = GetProtocolInfo(iProtocol)
    global GlobalData;
    sProtocol = GlobalData.DataBase.ProtocolInfo(iProtocol);
end

%% ===== FULL PATH =====
function f = GetCanonicalPath(f)
    jFile = java.io.File(f);
    f = char(jFile.getCanonicalPath());
end

%% ===== RESTORE USER PREFERENCES =====
function RestoreUserPreferences(UserDbFile, BackupDbFile)
    brainstorm stop;
    if file_exist(BackupDbFile)
        copyfile(BackupDbFile, UserDbFile, 'f');
        delete(BackupDbFile);
    end
end


%% ===== TEST LIST =====
function AllTests = GetTestList()
    AllTests = {'db_guard', 'protocol_guard', 'install', 'run_spaces', 'run_error', 'startup_error', ...
                'stl_roundtrip', 'check_surfaces', 'check_crossing', 'read_msh', 'orientation_quality', ...
                'mesh_spheres', 'tissue_sizes', 'graded_refine', 'graded_refine_far', 'algorithms', 'reject_bad_input', ...
                'missing_layer', 'remesh_crossing', 'export_msh', 'order2', ...
                'compute_db', 'process_pipeline', 'parse_tissue_sizes', ...
                'mixed_subjects', 'duplicate_labels', ...
                'remesh_surface', 'refine_fem', 'refine_reject_nonnested', ...
                'refine_factor', 'refine_tissue_order', 'refine_reject_hexa', 'refine_readonly', ...
                'estimate_elements', 'tissue_labels_override', 'panel_smoke', ...
                'remesh_head_surface', 'fem_mesh_method', 'real_head_vs_iso2mesh'};
end


%% ==============================================================================================
%  ===== TESTS: PLUGIN AND RUNNER ===============================================================
%  ==============================================================================================

%% ===== TEST: INSTALL =====
function test_install(ctx)
    [isOk, errMsg] = bst_plugin('Install', 'gmsh', 0);
    assert(isOk, ['Plugin installation failed: ' errMsg]);
    exe = bst_gmsh('GetExe');
    assert(exist(exe, 'file') == 2, ['gmsh executable not found: ' exe]);
    PlugDesc = bst_plugin('GetSupported', 'gmsh');
    ver = bst_gmsh('Version');
    assert(strcmp(strtrim(ver), PlugDesc.Version), ['Installed gmsh version ' ver ' instead of ' PlugDesc.Version '.']);
    % Native binaries: downloaded by the compiled version too (not bundled), test file found in the plugin folders
    assert(PlugDesc.CompiledStatus == 1, 'gmsh must be downloaded at runtime by the compiled Brainstorm (CompiledStatus=1).');
    assert(~isempty(strfind(which(PlugDesc.TestFile), [filesep 'plugins' filesep 'gmsh' filesep])), ['Test file not found in the plugin: ' PlugDesc.TestFile]);
    % Brainstorm readme displayed after installation (requirements, usage)
    ReadmeFile = bst_plugin('GetReadmeFile', PlugDesc);
    assert(~isempty(strfind(ReadmeFile, 'gmsh_readme.txt')), ['Wrong readme file: ' ReadmeFile]);
end

%% ===== TEST: SURFACES FROM DIFFERENT SUBJECTS ARE REJECTED =====
function test_mixed_subjects(ctx)
    [iSubjectA, SurfFilesA] = CreateSphereSubject('MixedA');
    [iSubjectB, SurfFilesB] = CreateSphereSubject('MixedB');
    SurfFiles = {SurfFilesA{1}, SurfFilesB{2}, SurfFilesA{3}};
    [Surfs, errMsg] = process_fem_mesh_gmsh('LoadSurfaces', iSubjectA, SurfFiles);
    assert(~isempty(strfind(errMsg, 'same subject')), ['Surfaces from two subjects accepted: ' errMsg]);
    [Surfs, errMsg] = process_fem_mesh_gmsh('LoadSurfaces', iSubjectB, SurfFilesA);
    assert(~isempty(strfind(errMsg, 'same subject')), ['Surfaces of another subject accepted: ' errMsg]);
    [Surfs, errMsg] = process_fem_mesh_gmsh('LoadSurfaces', iSubjectA, SurfFilesA);
    assert(isempty(errMsg), ['Surfaces of one subject rejected: ' errMsg]);
end

%% ===== TEST: DUPLICATED TISSUE LABELS ARE REJECTED =====
function test_duplicate_labels(ctx)
    Surfs = GetSphereSurfs([0.07, 0.08, 0.09], {'brain', 'skull', ' Skull'});
    AssertError(@() process_fem_mesh_gmsh('MeshSurfaces', Surfs, GetFastOptions()), 'skull');
    AssertError(@() process_fem_mesh_gmsh('MeshSurfaces', Surfs, GetFastOptions()), 'unique');
    [iSubject, SurfFiles] = CreateSphereSubject('DuplicateLabels');
    OPTIONS = GetFastOptions();
    OPTIONS.TissueLabels = {'brain', 'scalp', 'scalp'};
    [FemFile, errMsg] = process_fem_mesh_gmsh('Compute', iSubject, SurfFiles, OPTIONS, 0);
    assert(isempty(FemFile) && ~isempty(strfind(errMsg, 'unique')), ['Duplicated labels accepted: ' errMsg]);
end

%% ===== TEST: ELEMENT SIZES PER TISSUE TYPED AS TEXT =====
function test_parse_tissue_sizes(ctx)
    [S, errMsg] = process_fem_mesh_gmsh('ParseTissueSizes', 'brain=3.5, Skull = 2.5,scalp=4');
    assert(isempty(errMsg) && isequal(S, struct('brain', 3.5, 'skull', 2.5, 'scalp', 4)), ['Valid sizes rejected: ' errMsg]);
    [S, errMsg] = process_fem_mesh_gmsh('ParseTissueSizes', '');
    assert(isempty(errMsg) && isempty(fieldnames(S)), 'Empty string should give no sizes.');
    BadList = {'brain=1e-3, scalp=3', 'skull=-2', 'brain=0', 'brain=2..5', 'brain 2', 'brain=2; skull=3', 'brain=2, brain=3'};
    for i = 1:length(BadList)
        [S, errMsg] = process_fem_mesh_gmsh('ParseTissueSizes', BadList{i});
        assert(~isempty(errMsg), ['Invalid sizes accepted: "' BadList{i} '"']);
    end
end

%% ===== TEST: A DATABASE FOLDER NOT CREATED BY THE TESTS IS NEVER DELETED =====
function test_db_guard(ctx)
    GuardDir = fullfile(ctx.TestDir, 'db_guard');
    if isfolder(GuardDir)
        rmdir(GuardDir, 's');
    end
    % Existing folder with user data: error, data kept
    UserFile = fullfile(GuardDir, 'brainstorm_db_test_gmsh', 'Protocol01', 'data.mat');
    mkdir(fileparts(UserFile));
    fid = fopen(UserFile, 'w'); fclose(fid);
    AssertError(@() PrepareDbDir(GuardDir), 'not created by test_gmsh');
    assert(exist(UserFile, 'file') == 2, 'User data deleted.');
    % Folder created by the tests: emptied and re-created
    rmdir(GuardDir, 's');
    DbDir = PrepareDbDir(GuardDir);
    fid = fopen(fullfile(DbDir, 'old.mat'), 'w'); fclose(fid);
    DbDir = PrepareDbDir(GuardDir);
    assert(isfolder(DbDir) && ~exist(fullfile(DbDir, 'old.mat'), 'file'), 'Test database folder not re-created.');
    rmdir(GuardDir, 's');
end

%% ===== TEST: AN EXISTING PROTOCOL OUTSIDE OF THE TEST FOLDER IS NEVER DELETED =====
function test_protocol_guard(ctx)
    OtherDbDir = fullfile(ctx.TestDir, 'other_db');
    if ~isfolder(OtherDbDir)
        mkdir(OtherDbDir);
    end
    gui_brainstorm('CreateProtocol', 'TestGmshGuard', 0, 0, OtherDbDir);
    cleanGuard = onCleanup(@() gui_brainstorm('DeleteProtocol', 'TestGmshGuard'));
    assert(~IsTestProtocol('TestGmshGuard', fullfile(ctx.TestDir, 'brainstorm_db_test_gmsh')), 'Protocol outside of the test folder considered as a test protocol.');
    assert(IsTestProtocol('TestGmshGuard', OtherDbDir), 'Protocol inside the test folder not recognized.');
    assert(IsTestProtocol('DoesNotExist', OtherDbDir), 'Missing protocol should be safe to create.');
end

%% ===== TEST: PATH WITH SPACES =====
function test_run_spaces(ctx)
    GeoDir = fullfile(ctx.TestDir, 'dir with space');
    if ~isfolder(GeoDir)
        mkdir(GeoDir);
    end
    GeoFile = WriteText(fullfile(GeoDir, 'point.geo'), 'Point(1) = {0, 0, 0};');
    status = bst_gmsh('Run', GeoFile, '');
    assert(status == 0, 'gmsh returned a non-zero status.');
end

%% ===== TEST: ERROR REPORTING =====
function test_run_error(ctx)
    GeoFile = WriteText(fullfile(ctx.TestDir, 'error.geo'), 'Merge "does_not_exist.stl";');
    try
        bst_gmsh('Run', GeoFile, '');
        isError = 0;
    catch e
        isError = 1;
        assert(~isempty(strfind(e.message, 'does_not_exist')), 'Error message does not contain the gmsh log.');
        assert(~isempty(strfind(e.message, GeoFile)), 'Error message does not contain the .geo file path.');
    end
    assert(isError, 'bst_gmsh(''Run'') did not raise an error on a gmsh failure.');
end


%% ===== TEST: GMSH CANNOT START (MISSING SYSTEM LIBRARIES) =====
function test_startup_error(ctx)
    % Linux: missing system library
    msg = bst_gmsh('GetStartupError', 127, '/home/u/gmsh: error while loading shared libraries: libGLU.so.1: cannot open shared object file: No such file or directory');
    assert(~isempty(strfind(msg, 'libGLU.so.1')), 'Linux: missing library not named.');
    assert(~isempty(strfind(msg, 'apt install')) && ~isempty(strfind(msg, 'dnf install')), 'Linux: install commands missing.');
    % Linux: libstdc++ too old
    msg = bst_gmsh('GetStartupError', 1, '/home/u/gmsh: /usr/lib64/libstdc++.so.6: version `GLIBCXX_3.4.21'' not found');
    assert(~isempty(strfind(msg, 'GLIBCXX_3.4.21')), 'Linux: missing symbol version not named.');
    % macOS: library not loaded, or blocked by Gatekeeper
    msg = bst_gmsh('GetStartupError', 134, 'dyld[123]: Library not loaded: @rpath/libgmsh.4.15.dylib');
    assert(~isempty(strfind(msg, 'libgmsh.4.15.dylib')) && ~isempty(strfind(msg, 'xattr')), 'macOS: library or quarantine hint missing.');
    % Windows: DLL not found (STATUS_DLL_NOT_FOUND = 0xC0000135)
    msg = bst_gmsh('GetStartupError', -1073741515, '');
    assert(~isempty(strfind(msg, 'gmsh-4.15.dll')) || ~isempty(strfind(msg, 'DLL')), 'Windows: DLL hint missing.');
    % Normal gmsh errors are not startup errors
    assert(isempty(bst_gmsh('GetStartupError', 1, 'Error   : Wrong topology of boundary mesh for parametrization')), 'gmsh error reported as a startup error.');
    assert(isempty(bst_gmsh('GetStartupError', 0, '')), 'Success reported as a startup error.');
end


%% ===== TEST: INTERSECTING SURFACES WITH ALL THEIR VERTICES ON THE CORRECT SIDE =====
function test_check_crossing(ctx)
    % Inner sphere, rotated so that none of its vertices is on the radial line of the spike
    [Vin, Fin] = bst_gmsh('Sphere', 0.07, 162);
    a = 0.3;
    Vin = Vin * [cos(a) -sin(a) 0; sin(a) cos(a) 0; 0 0 1];
    % Outer sphere with one vertex pulled inwards through the inner sphere
    [Vout, Fout] = bst_gmsh('Sphere', 0.09, 642);
    Vout(1,:) = Vout(1,:) / norm(Vout(1,:)) * 0.05;
    Surfs = struct('Vertices', {Vin, Vout}, 'Faces', {Fin, Fout}, 'Label', {'brain', 'scalp'});
    [isOk, errMsg] = bst_gmsh('CheckSurfaces', Surfs);
    assert(~isOk && ~isempty(strfind(errMsg, 'intersect')), ['Intersecting surfaces accepted: ' errMsg]);
    % Surfaces sharing a vertex are not strictly nested
    Surfs = GetSphereSurfs([0.07, 0.08], {'brain', 'scalp'});
    Surfs(2).Vertices(1,:) = Surfs(1).Vertices(1,:);
    [isOk, errMsg] = bst_gmsh('CheckSurfaces', Surfs);
    assert(~isOk && ~isempty(strfind(errMsg, 'not inside')), ['Surfaces sharing a vertex accepted: ' errMsg]);
    % Vertex of the outer surface touching the inside of a face of the inner surface
    [Vout, Fout] = bst_gmsh('Sphere', 0.09, 642);
    dir = Vout(1,:) / norm(Vout(1,:));
    for iFace = 1:size(Fin, 1)
        V0 = Vin(Fin(iFace,1),:);
        e1 = Vin(Fin(iFace,2),:) - V0;
        e2 = Vin(Fin(iFace,3),:) - V0;
        h = cross(dir, e2);
        f = 1 / dot(e1, h);
        u = f * dot(-V0, h);
        q = cross(-V0, e1);
        v = f * dot(dir, q);
        t = f * dot(e2, q);
        if (u > 0.1) && (v > 0.1) && (u + v < 0.9) && (t > 0)
            Vout(1,:) = t * dir;
            break;
        end
    end
    assert(abs(norm(Vout(1,:)) - 0.07) < 0.002, 'Test setup: no inner face found on the ray.');
    Surfs = struct('Vertices', {Vin, Vout}, 'Faces', {Fin, Fout}, 'Label', {'brain', 'scalp'});
    [isOk, errMsg] = bst_gmsh('CheckSurfaces', Surfs);
    assert(~isOk && ~isempty(strfind(errMsg, 'intersect')), ['Touching surfaces accepted: ' errMsg]);
end


%% ==============================================================================================
%  ===== TESTS: SURFACES, MSH READER, QUALITY ===================================================
%  ==============================================================================================

%% ===== TEST: STL ROUND TRIP =====
function test_stl_roundtrip(ctx)
    [Vertices, Faces] = bst_gmsh('Sphere', 0.08, 642);
    % Coordinates are written in millimeters
    StlFile = fullfile(ctx.TestDir, 'sphere.stl');
    bst_gmsh('WriteStl', StlFile, Vertices, Faces);
    StlVert = ReadStlVertices(StlFile);
    assert(size(StlVert,1) == 3 * size(Faces,1), 'Wrong number of vertices in the STL file.');
    d = min(sqrt(sum((permute(StlVert, [1 3 2]) - permute(Vertices * 1000, [3 1 2])) .^ 2, 3)), [], 2);
    assert(max(d) < 1e-6 * 1000, 'STL coordinates are not the surface coordinates in millimeters.');
    % Inward-oriented surface is written with outward normals
    bst_gmsh('WriteStl', StlFile, Vertices, Faces(:, [1 3 2]));
    StlVert = ReadStlVertices(StlFile);
    assert(SignedVolume(StlVert) > 0, 'Inward-oriented surface was not flipped.');
end

%% ===== TEST: CHECK SURFACES =====
function test_check_surfaces(ctx)
    Surfs = GetSphereSurfs([0.07, 0.08, 0.09], {'brain', 'skull', 'scalp'});
    [isOk, errMsg] = bst_gmsh('CheckSurfaces', Surfs);
    assert(isOk, ['Nested spheres rejected: ' errMsg]);
    % Wrong order
    [isOk, errMsg] = bst_gmsh('CheckSurfaces', Surfs([2 1 3]));
    assert(~isOk && ~isempty(strfind(errMsg, 'not inside')), 'Non-nested surfaces not detected.');
    % Open surface
    SurfsOpen = Surfs;
    SurfsOpen(2).Faces(1,:) = [];
    [isOk, errMsg] = bst_gmsh('CheckSurfaces', SurfsOpen);
    assert(~isOk && ~isempty(strfind(errMsg, 'open')), 'Open surface not detected.');
    % Inward-oriented surfaces
    SurfsInward = Surfs;
    for i = 1:3
        SurfsInward(i).Faces = Surfs(i).Faces(:, [1 3 2]);
    end
    [isOk, errMsg] = bst_gmsh('CheckSurfaces', SurfsInward);
    assert(isOk, ['Inward-oriented nested spheres rejected: ' errMsg]);
    % Unwelded vertices (each face has its own three vertices)
    SurfsDup = Surfs;
    SurfsDup(1).Vertices = Surfs(1).Vertices(Surfs(1).Faces', :);
    SurfsDup(1).Faces = reshape(1:numel(Surfs(1).Faces), 3, [])';
    [isOk, errMsg] = bst_gmsh('CheckSurfaces', SurfsDup);
    assert(isOk, ['Surface with duplicated vertices rejected: ' errMsg]);
end

%% ===== TEST: READ MSH 4.1 =====
function test_read_msh(ctx)
    strMsh = strjoin({'$MeshFormat', '4.1 0 8', '$EndMeshFormat', ...
        '$Nodes', '2 8 10 17', ...
        '3 1 0 4', '10', '11', '12', '13', '0 0 0', '1 0 0', '0 1 0', '0 0 1', ...
        '3 2 0 4', '14', '15', '16', '17', '1 1 1', '2 0 0', '0 2 0', '0 0 2', ...
        '$EndNodes', ...
        '$Elements', '3 4 1 4', ...
        '0 1 15 1', '1 10', ...
        '3 1 4 2', '2 10 11 12 13', '3 11 12 13 14', ...
        '3 2 4 1', '4 11 15 16 17', ...
        '$EndElements'}, char(10));
    MshFile = WriteText(fullfile(ctx.TestDir, 'fixture.msh'), strMsh);
    [node, elem] = bst_gmsh('ReadMsh', MshFile);
    assert(isequal(size(node), [8 3]), 'Wrong number of nodes.');
    assert(isequal(size(elem), [3 5]), 'Wrong size of element matrix.');
    assert(isequal(elem(:,5)', [1 1 2]), 'Wrong entity tags.');
    assert(isequal(elem(1,1:4), [1 2 3 4]) && isequal(elem(3,1:4), [2 6 7 8]), 'Node tags not remapped to indices.');
    assert(abs(node(5,1) - 1e-3) < 1e-12, 'Coordinates not converted from millimeters to meters.');
end

%% ===== TEST: ORIENTATION AND QUALITY =====
function test_orientation_quality(ctx)
    node = [1 1 1; 1 -1 -1; -1 1 -1; -1 -1 1] * 0.01;
    elem = [1 2 3 4 1; 1 2 4 3 1];
    elem = bst_gmsh('FixOrientation', node, elem);
    Q = bst_gmsh('MeshQuality', node, elem);
    assert(all(Q.Volume > 0), 'Negative volumes after FixOrientation.');
    assert(all(abs(Q.Gamma - 1) < 1e-9), 'Quality of a regular tetrahedron is not 1.');
    assert(Q.Tissue(1).nElem == 2, 'Wrong number of elements per tissue.');
    % Flat element (four coplanar nodes): cannot be fixed, must be rejected
    node(5,:) = (node(1,:) + node(2,:) + node(3,:)) / 3;
    elem(3,:) = [1 2 3 5 1];
    AssertError(@() bst_gmsh('FixOrientation', node, elem), 'null volume');
end


%% ==============================================================================================
%  ===== TESTS: CORE MESHER =====================================================================
%  ==============================================================================================

%% ===== TEST: MESH NESTED SPHERES =====
function test_mesh_spheres(ctx)
    Surfs = GetSphereSurfs([0.07, 0.08, 0.09], {'brain', 'skull', 'scalp'}, 2562);
    [node, elem, TissueLabels, Q] = process_fem_mesh_gmsh('MeshSurfaces', Surfs, GetFastOptions());
    assert(isequal(unique(elem(:,5))', 1:3), 'Labels are not 1..3.');
    assert(isequal(TissueLabels, {'brain', 'skull', 'scalp'}), 'Wrong tissue labels.');
    assert(all(Q.Volume > 0), 'Some tetrahedra have a negative volume.');
    assert(isequal(unique(elem(:,1:4))', 1:size(node,1)), 'Some nodes are not used by any element.');
    % Volumes of the layers compared with the volumes enclosed by the input surfaces
    volSurf = arrayfun(@(s) EnclosedVolume(s.Vertices, s.Faces), Surfs);
    volExpected = diff([0, volSurf]);
    for t = 1:3
        err = abs(Q.Tissue(t).TotalVolume - volExpected(t)) / volExpected(t);
        assert(err < 0.02, sprintf('Volume of tissue %d differs by %.1f%% from the input surfaces.', t, err*100));
    end
end

%% ===== TEST: SIZE PER TISSUE =====
function test_tissue_sizes(ctx)
    Surfs = GetSphereSurfs([0.07, 0.08, 0.09], {'brain', 'skull', 'scalp'});
    OPTIONS = GetFastOptions();
    OPTIONS.TissueSizes.brain = 4;
    OPTIONS.TissueSizes.skull = 6;
    OPTIONS.TissueSizes.scalp = 8;
    % Delaunay follows the requested sizes most closely
    OPTIONS.Algorithm = 'delaunay';
    [node, elem, TissueLabels, Q] = process_fem_mesh_gmsh('MeshSurfaces', Surfs, OPTIONS);
    assert(Q.Tissue(1).MeanEdge < Q.Tissue(3).MeanEdge, 'Brain elements are not smaller than scalp elements.');
    err = abs(Q.Tissue(1).MeanEdge * 1000 - 4) / 4;
    assert(err < 0.35, sprintf('Mean edge in brain is %.2f mm (target 4 mm).', Q.Tissue(1).MeanEdge * 1000));
end

%% ===== TEST: GRADED REFINEMENT =====
function test_graded_refine(ctx)
    Surfs = GetSphereSurfs([0.07, 0.08, 0.09], {'brain', 'skull', 'scalp'});
    OPTIONS = GetFastOptions();
    [OPTIONS.RefineVertices, tmp] = bst_gmsh('Sphere', 0.05, 162);
    OPTIONS.RefineMin     = 2;
    OPTIONS.RefineDistMin = 2;
    OPTIONS.RefineDistMax = 10;
    % Delaunay: strong refinement; HXT (default): weaker, but in the right direction
    AlgList = {'delaunay', 'hxt'};
    MaxRatio = [0.6, 0.85];
    for iAlg = 1:length(AlgList)
        OPTIONS.Algorithm = AlgList{iAlg};
        [node, elem, TissueLabels, Q] = process_fem_mesh_gmsh('MeshSurfaces', Surfs, OPTIONS);
        % Distance between element centroids and the refinement sphere
        centroid = (node(elem(:,1),:) + node(elem(:,2),:) + node(elem(:,3),:) + node(elem(:,4),:)) ./ 4;
        d = abs(sqrt(sum(centroid.^2, 2)) - 0.05);
        edgeNear = mean(Q.MeanEdgeElem(d < 0.003));
        edgeFar  = mean(Q.MeanEdgeElem(d > 0.015 & elem(:,5) == 1));
        assert(edgeNear < MaxRatio(iAlg) * edgeFar, sprintf('No refinement (%s): edge near %.2f mm, far %.2f mm.', AlgList{iAlg}, edgeNear*1000, edgeFar*1000));
    end
end

%% ===== TEST: GRADED REFINEMENT DOES NOT CHANGE THE ELEMENTS FAR FROM THE POINTS =====
function test_graded_refine_far(ctx)
    Surfs = GetSphereSurfs([0.07, 0.08, 0.09], {'brain', 'skull', 'scalp'});
    OPTIONS = GetFastOptions();
    OPTIONS.Algorithm   = 'delaunay';
    OPTIONS.GlobalSize  = 3;
    OPTIONS.TissueSizes = struct('brain', 6, 'skull', 6, 'scalp', 10);
    % Reference: no refinement
    [node, elem, TissueLabels, Q0] = process_fem_mesh_gmsh('MeshSurfaces', Surfs, OPTIONS);
    % Refinement around a sphere of radius 50 mm, up to 10 mm: the scalp (80-90 mm) is not affected
    [OPTIONS.RefineVertices, tmp] = bst_gmsh('Sphere', 0.05, 162);
    OPTIONS.RefineMin     = 2;
    OPTIONS.RefineDistMin = 2;
    OPTIONS.RefineDistMax = 10;
    [node, elem, TissueLabels, Q1] = process_fem_mesh_gmsh('MeshSurfaces', Surfs, OPTIONS);
    ratio = Q1.Tissue(3).MeanEdge / Q0.Tissue(3).MeanEdge;
    assert(ratio > 0.85, sprintf('Scalp elements changed by a refinement 30 mm away: edge ratio %.2f.', ratio));
    % Invalid distance range
    OPTIONS.RefineDistMax = 1;
    AssertError(@() process_fem_mesh_gmsh('MeshSurfaces', Surfs, OPTIONS), 'distance');
end

%% ===== TEST: 3D ALGORITHMS =====
function test_algorithms(ctx)
    Surfs = GetSphereSurfs([0.07, 0.08, 0.09], {'brain', 'skull', 'scalp'});
    OPTIONS = GetFastOptions();
    for alg = {'delaunay', 'hxt', 'frontal'}
        OPTIONS.Algorithm = alg{1};
        [node, elem] = process_fem_mesh_gmsh('MeshSurfaces', Surfs, OPTIONS);
        assert(isequal(unique(elem(:,5))', 1:3), ['Algorithm ' alg{1} ': labels are not 1..3.']);
    end
end

%% ===== TEST: REJECT INVALID SURFACES =====
function test_reject_bad_input(ctx)
    Surfs = GetSphereSurfs([0.07, 0.08, 0.09], {'brain', 'skull', 'scalp'});
    OPTIONS = GetFastOptions();
    SurfsOpen = Surfs;
    SurfsOpen(1).Faces(1,:) = [];
    AssertError(@() process_fem_mesh_gmsh('MeshSurfaces', SurfsOpen, OPTIONS), 'open');
    AssertError(@() process_fem_mesh_gmsh('MeshSurfaces', Surfs([2 1 3]), OPTIONS), 'not inside');
end

%% ===== TEST: LAYER TOO THIN =====
function test_missing_layer(ctx)
    Surfs = GetSphereSurfs([0.08, 0.0801, 0.09], {'brain', 'skull', 'scalp'});
    OPTIONS = GetFastOptions();
    OPTIONS.TissueSizes.skull = 5;
    % gmsh can still mesh a very thin layer: the problem must be reported in the warnings
    [node, elem, TissueLabels, Q] = process_fem_mesh_gmsh('MeshSurfaces', Surfs, OPTIONS);
    assert(~isempty(Q.Warnings) && any(~cellfun(@isempty, strfind(Q.Warnings, 'skull'))), 'Thin skull layer not reported in the warnings.');
end

%% ===== TEST: REMESHED SURFACES THAT INTERSECT ARE REPLACED WITH THE ORIGINAL SURFACES =====
function test_remesh_crossing(ctx)
    % Two very close interfaces (0.15 mm) with different vertex positions, remeshed independently with large elements
    Surfs = GetSphereSurfs([0.08, 0.08015, 0.09], {'brain', 'skull', 'scalp'});
    [Surfs(1).Vertices, Surfs(1).Faces] = bst_gmsh('Sphere', 0.08, 2562);
    [Surfs(2).Vertices, Surfs(2).Faces] = bst_gmsh('Sphere', 0.08015, 2562);
    a = 0.3;
    Surfs(1).Vertices = Surfs(1).Vertices * [cos(a) -sin(a) 0; sin(a) cos(a) 0; 0 0 1];
    [isOk, errMsg] = bst_gmsh('CheckSurfaces', Surfs);
    assert(isOk, ['Input surfaces should be valid: ' errMsg]);
    OPTIONS = GetFastOptions();
    OPTIONS.LayerSizes = [12, 12, 12];
    [node, elem, TissueLabels, Q] = process_fem_mesh_gmsh('MeshSurfaces', Surfs, OPTIONS);
    assert(isequal(unique(elem(:,5))', 1:3), 'Missing tissues.');
    assert(any(~cellfun(@isempty, strfind(Q.Warnings, 'intersect'))), ['No warning about intersecting remeshed surfaces: ' strjoin(Q.Warnings, ' | ')]);
end

%% ===== TEST: EXPORT MSH =====
function test_export_msh(ctx)
    Surfs = GetSphereSurfs([0.07, 0.08, 0.09], {'brain', 'skull', 'scalp'});
    OPTIONS = GetFastOptions();
    OPTIONS.ExportMsh = 1;
    [node, elem, TissueLabels, Q, MshFile] = process_fem_mesh_gmsh('MeshSurfaces', Surfs, OPTIONS);
    assert(exist(MshFile, 'file') == 2, 'Exported .msh file not found.');
    [nodeMsh, elemMsh] = bst_gmsh('ReadMsh', MshFile);
    assert(size(elemMsh,1) == size(elem,1), 'Exported .msh does not contain the same elements.');
    delete(MshFile);
    % Meshing error: no temporary folder left, even if the export was requested
    nTmpBefore = length(dir(bst_fullfile(bst_get('BrainstormTmpDir'), 'gmsh*')));
    OPTIONS.Algorithm = 'unknown';
    AssertError(@() process_fem_mesh_gmsh('MeshSurfaces', Surfs, OPTIONS), 'Unknown 3D algorithm');
    nTmpAfter = length(dir(bst_fullfile(bst_get('BrainstormTmpDir'), 'gmsh*')));
    assert(nTmpAfter == nTmpBefore, 'Temporary folder left after a meshing error.');
    % Refine with export: .msh saved next to the new FEM file
    [iSubject, SurfFiles] = CreateSphereSubject('SpheresExport');
    FemFile = process_fem_mesh_gmsh('Compute', iSubject, SurfFiles, GetFastOptions(), 0);
    NewFem = process_fem_mesh_gmsh('RefineFem', FemFile, struct('RefineFactor', 1, 'ExportMsh', 1));
    [FemDir, FemBase] = bst_fileparts(file_fullpath(NewFem));
    assert(exist(bst_fullfile(FemDir, [FemBase '.msh']), 'file') == 2, 'Refine with gmsh: .msh file not exported.');
    nTmpEnd = length(dir(bst_fullfile(bst_get('BrainstormTmpDir'), 'gmsh*')));
    assert(nTmpEnd == nTmpBefore, 'Temporary files left after Refine with gmsh.');
end

%% ===== TEST: SECOND-ORDER ELEMENTS =====
function test_order2(ctx)
    Surfs = GetSphereSurfs([0.07, 0.08, 0.09], {'brain', 'skull', 'scalp'});
    OPTIONS = GetFastOptions();
    OPTIONS.Order = 2;
    OPTIONS.ExportMsh = 1;
    [node, elem, TissueLabels, Q, MshFile] = process_fem_mesh_gmsh('MeshSurfaces', Surfs, OPTIONS);
    assert(size(elem,2) == 5 && all(Q.Volume > 0), 'First-order mesh not returned for order 2.');
    assert(isequal(unique(elem(:,1:4))', 1:size(node,1)), 'Second-order nodes kept in the first-order mesh.');
    strMsh = fileread(MshFile);
    delete(MshFile);
    assert(~isempty(regexp(strMsh, '(?m)^3 \d+ 11 \d+', 'once')), 'No 10-node tetrahedra in the exported .msh file.');
end


%% ==============================================================================================
%  ===== TESTS: DATABASE AND PIPELINE ===========================================================
%  ==============================================================================================

%% ===== TEST: COMPUTE AND SAVE IN DATABASE =====
function test_compute_db(ctx)
    [iSubject, SurfFiles] = CreateSphereSubject('Spheres');
    OPTIONS = GetFastOptions();
    % Surfaces given in random order: scalp, inner skull, outer skull
    [FemFile, errMsg] = process_fem_mesh_gmsh('Compute', iSubject, SurfFiles([3 1 2]), OPTIONS, 0);
    assert(isempty(errMsg), ['Compute failed: ' errMsg]);
    assert(exist(file_fullpath(FemFile), 'file') == 2, 'FEM file not saved.');
    FemMat = load(file_fullpath(FemFile));
    assert(isequal(FemMat.TissueLabels, {'brain', 'skull', 'scalp'}), ['Wrong tissue labels: ' strjoin(FemMat.TissueLabels, ', ')]);
    assert(~isempty(regexp(FemMat.Comment, '^FEM \d+V \(gmsh, 3 layers\)$', 'once')), ['Wrong comment: ' FemMat.Comment]);
    assert(~isempty(regexp(FemFile, 'tess_fem_gmsh_\d+V', 'once')), ['Wrong file name: ' FemFile]);
    assert(~isempty(FemMat.History), 'No history in the FEM file.');
    assert(isequal(size(FemMat.Elements, 2), 4) && (length(FemMat.Tissue) == size(FemMat.Elements, 1)), 'Wrong FEM structure.');
    % File registered in the database
    sSubject = bst_get('Subject', iSubject);
    assert(any(strcmp(file_win2unix(FemFile), cellfun(@file_win2unix, {sSubject.Surface.FileName}, 'UniformOutput', 0))), 'FEM file not registered in the subject.');
end

%% ===== TEST: PIPELINE PROCESS =====
function test_process_pipeline(ctx)
    [iSubject, SurfFiles] = CreateSphereSubject('SpheresPipe');
    sSubject = bst_get('Subject', iSubject);
    nSurfBefore = length(sSubject.Surface);
    bst_process('CallProcess', 'process_fem_mesh_gmsh', [], [], ...
        'subjectname', 'SpheresPipe', ...
        'globalsize',  6, ...
        'tissuesizes', 'brain=6, skull=6, scalp=6');
    sSubject = bst_get('Subject', iSubject);
    assert(length(sSubject.Surface) == nSurfBefore + 1, 'The process did not add a FEM mesh to the subject.');
    assert(~isempty(strfind(sSubject.Surface(end).Comment, 'gmsh')), 'The new surface is not the gmsh FEM mesh.');
end


%% ==============================================================================================
%  ===== TESTS: SURFACE REMESH AND FEM REFINE ===================================================
%  ==============================================================================================

%% ===== TEST: REMESH SURFACE =====
function test_remesh_surface(ctx)
    [iSubject, SurfFiles] = CreateSphereSubject('SpheresRemesh');
    NewFile = process_fem_mesh_gmsh('RemeshSurface', SurfFiles{3}, 2, 40);
    [sSubject, iSubj, iSurf] = bst_get('SurfaceFile', NewFile);
    assert(~isempty(iSurf), 'Remeshed surface not registered in the database.');
    assert(strcmpi(sSubject.Surface(iSurf).SurfaceType, 'Scalp'), 'Surface type not preserved.');
    sSurf = in_tess_bst(NewFile);
    [isOk, errMsg] = bst_gmsh('CheckSurfaces', struct('Vertices', sSurf.Vertices, 'Faces', sSurf.Faces, 'Label', 'scalp'));
    assert(isOk, ['Remeshed surface is not closed: ' errMsg]);
    edges = sort([sSurf.Faces(:,[1 2]); sSurf.Faces(:,[2 3]); sSurf.Faces(:,[3 1])], 2);
    meanEdge = mean(sqrt(sum((sSurf.Vertices(edges(:,1),:) - sSurf.Vertices(edges(:,2),:)).^2, 2))) * 1000;
    assert(abs(meanEdge - 2) / 2 < 0.3, sprintf('Mean edge of the remeshed surface is %.2f mm (target 2 mm).', meanEdge));
end

%% ===== TEST: REFINE FEM MESH =====
function test_refine_fem(ctx)
    [iSubject, SurfFiles] = CreateSphereSubject('SpheresRefine');
    OPTIONS = GetFastOptions();
    OPTIONS.TissueSizes.scalp = 8;
    FemFile = process_fem_mesh_gmsh('Compute', iSubject, SurfFiles, OPTIONS, 0);
    FemMat = load(file_fullpath(FemFile));
    % Refine with smaller elements
    OPTIONS.GlobalSize = 4;
    OPTIONS.TissueSizes = struct('brain', 4, 'skull', 4, 'scalp', 4);
    NewFem = process_fem_mesh_gmsh('RefineFem', FemFile, OPTIONS);
    NewMat = load(file_fullpath(NewFem));
    assert(size(NewMat.Elements, 1) > size(FemMat.Elements, 1), 'The refined mesh does not have more elements.');
    assert(isequal(NewMat.TissueLabels, FemMat.TissueLabels), 'Tissue labels changed.');
    assert(isequal(unique(NewMat.Tissue)', 1:3), 'Wrong tissue indices in the refined mesh.');
end

%% ===== TEST: REFINE BY A FACTOR OF THE CURRENT ELEMENT SIZE =====
function test_refine_factor(ctx)
    [iSubject, SurfFiles] = CreateSphereSubject('SpheresRefineFactor');
    FemFile = process_fem_mesh_gmsh('Compute', iSubject, SurfFiles, GetFastOptions(), 0);
    FemMat = load(file_fullpath(FemFile));
    NewFem = process_fem_mesh_gmsh('RefineFem', FemFile, struct('RefineFactor', 0.6));
    NewMat = load(file_fullpath(NewFem));
    Q0 = bst_gmsh('MeshQuality', FemMat.Vertices, [FemMat.Elements, FemMat.Tissue]);
    Q1 = bst_gmsh('MeshQuality', NewMat.Vertices, [NewMat.Elements, NewMat.Tissue]);
    for t = 1:3
        ratio = Q1.Tissue(t).MeanEdge / Q0.Tissue(t).MeanEdge;
        assert((ratio > 0.4) && (ratio < 0.8), sprintf('Tissue %d: edge ratio %.2f (expected about 0.6).', t, ratio));
    end
end

%% ===== TEST: REFINE A MESH WITH TISSUES NUMBERED FROM OUTSIDE TO INSIDE =====
function test_refine_tissue_order(ctx)
    [iSubject, SurfFiles] = CreateSphereSubject('SpheresRefineOrder');
    FemFile = process_fem_mesh_gmsh('Compute', iSubject, SurfFiles, GetFastOptions(), 0);
    % Reverse the tissue numbering: 1=scalp, 2=skull, 3=brain
    FemMat = load(file_fullpath(FemFile));
    FemMat.Tissue = 4 - FemMat.Tissue;
    FemMat.TissueLabels = FemMat.TissueLabels(end:-1:1);
    FemMat.Comment = 'FEM reversed';
    RevFile = bst_fullfile(bst_fileparts(file_fullpath(FemFile)), 'tess_fem_reversed.mat');
    bst_save(RevFile, FemMat, 'v7');
    db_add_surface(iSubject, RevFile, FemMat.Comment);
    NewFem = process_fem_mesh_gmsh('RefineFem', file_short(RevFile), struct('RefineFactor', 1));
    NewMat = load(file_fullpath(NewFem));
    assert(isequal(sort(NewMat.TissueLabels), sort(FemMat.TissueLabels)), 'Tissue labels changed.');
    % The innermost tissue (closest to the center) must be the brain
    c = (NewMat.Vertices(NewMat.Elements(:,1),:) + NewMat.Vertices(NewMat.Elements(:,2),:) + NewMat.Vertices(NewMat.Elements(:,3),:) + NewMat.Vertices(NewMat.Elements(:,4),:)) / 4;
    r = sqrt(sum(c.^2, 2));
    [tmp, iMin] = min(r);
    assert(strcmp(NewMat.TissueLabels{NewMat.Tissue(iMin)}, 'brain'), 'Wrong tissue at the center of the refined mesh.');
end

%% ===== TEST: REFINE DOES NOT WRITE IN A READ-ONLY DATABASE =====
function test_refine_readonly(ctx)
    [iSubject, SurfFiles] = CreateSphereSubject('SpheresReadOnly');
    FemFile = process_fem_mesh_gmsh('Compute', iSubject, SurfFiles, GetFastOptions(), 0);
    bst_set('ReadOnly', 1);
    cleanRO = onCleanup(@() bst_set('ReadOnly', 0));
    AssertError(@() process_fem_mesh_gmsh('RefineFem', FemFile, struct('RefineFactor', 1)), 'read-only');
end

%% ===== TEST: REFINE REJECTS HEXAHEDRAL MESHES =====
function test_refine_reject_hexa(ctx)
    [iSubject, SurfFiles] = CreateSphereSubject('SpheresRefineHexa');
    FemFile = process_fem_mesh_gmsh('Compute', iSubject, SurfFiles, GetFastOptions(), 0);
    FemMat = load(file_fullpath(FemFile));
    FemMat.Elements = [FemMat.Elements, FemMat.Elements];
    FemMat.Comment = 'FEM hexa';
    HexFile = bst_fullfile(bst_fileparts(file_fullpath(FemFile)), 'tess_fem_hexa.mat');
    bst_save(HexFile, FemMat, 'v7');
    db_add_surface(iSubject, HexFile, FemMat.Comment);
    AssertError(@() process_fem_mesh_gmsh('RefineFem', file_short(HexFile), struct('RefineFactor', 1)), 'tetrahedral');
end

%% ===== TEST: REFINE REJECTS NON-NESTED MESHES =====
function test_refine_reject_nonnested(ctx)
    % Two adjacent cubes (side by side, not nested)
    [sSubject, iSubject] = db_add_subject('Cubes', [], 0, 0);
    FemMat = db_template('femmat');
    [FemMat.Vertices, elem] = GetTwoCubesMesh(0.05);
    FemMat.Elements     = elem(:,1:4);
    FemMat.Tissue       = elem(:,5);
    FemMat.TissueLabels = {'brain', 'skull'};
    FemMat.Comment      = 'FEM cubes';
    FemFile = bst_fullfile(bst_fileparts(file_fullpath(sSubject.FileName)), 'tess_fem_cubes.mat');
    bst_save(FemFile, FemMat, 'v7');
    db_add_surface(iSubject, FemFile, FemMat.Comment);
    AssertError(@() process_fem_mesh_gmsh('RefineFem', FemFile, GetFastOptions()), 'nested-shell meshes only');
end


%% ==============================================================================================
%  ===== TESTS: INTERACTIVE WINDOW ==============================================================
%  ==============================================================================================

%% ===== TEST: ESTIMATED NUMBER OF ELEMENTS =====
function test_estimate_elements(ctx)
    Surfs = GetSphereSurfs([0.07, 0.08, 0.09], {'brain', 'skull', 'scalp'});
    OPTIONS = GetFastOptions();
    OPTIONS.TissueSizes = struct('brain', 5, 'skull', 6, 'scalp', 7);
    nEstim = panel_femgmsh('EstimateElements', Surfs, OPTIONS);
    [node, elem] = process_fem_mesh_gmsh('MeshSurfaces', Surfs, OPTIONS);
    err = abs(nEstim - size(elem,1)) / size(elem,1);
    assert(err < 0.4, sprintf('Estimated %d elements, generated %d (%.0f%% error).', round(nEstim), size(elem,1), err*100));
end

%% ===== TEST: TISSUE LABELS EDITED IN THE WINDOW =====
function test_tissue_labels_override(ctx)
    [iSubject, SurfFiles] = CreateSphereSubject('SpheresLabels');
    OPTIONS = GetFastOptions();
    OPTIONS.TissueLabels = {'csf', 'bone', 'skin'};
    FemFile = process_fem_mesh_gmsh('Compute', iSubject, SurfFiles, OPTIONS, 0);
    FemMat = load(file_fullpath(FemFile), 'TissueLabels');
    assert(isequal(FemMat.TissueLabels, {'csf', 'bone', 'skin'}), 'Tissue labels from OPTIONS.TissueLabels not used.');
end


%% ===== TEST: INTERACTIVE WINDOW (NOT DISPLAYED) =====
function test_panel_smoke(ctx)
    [iSubject, SurfFiles] = CreateSphereSubject('SpheresPanel');
    Surfs = process_fem_mesh_gmsh('LoadSurfaces', iSubject, SurfFiles);
    sInput = struct('Surfs', Surfs, 'iSubject', iSubject, 'OPTIONS', process_fem_mesh_gmsh('GetDefaultOptions'));
    bstPanel = panel_femgmsh('CreatePanel', sInput);
    cleanMutex = onCleanup(@() bst_mutex('release', 'FemGmshOptions'));
    ctrl = get(bstPanel, 'sControls');
    % Edit the size of the first layer and read the options back
    ctrl.jTextSize(1).setText('4.5');
    OPTIONS = panel_femgmsh('GetOptions', ctrl);
    assert(isequal(OPTIONS.TissueLabels, {'brain', 'skull', 'scalp'}), 'Wrong labels read from the window.');
    assert(isequal(OPTIONS.LayerSizes, [4.5, 2.5, 3.5]), sprintf('Wrong sizes read from the window: %s', num2str(OPTIONS.LayerSizes)));
    assert(strcmp(OPTIONS.Algorithm, 'hxt') && (OPTIONS.Order == 1), 'Wrong default options in the window.');
    % The sizes of the layers are the only element sizes in the window
    assert(~isfield(ctrl, 'jTextGlobal'), 'The window still has a default element size field, ignored by the mesher.');
    % Invalid value is rejected
    ctrl.jTextSize(2).setText('-1');
    AssertError(@() panel_femgmsh('GetOptions', ctrl), 'size of layer 2');
end


%% ==============================================================================================
%  ===== TESTS: INTEGRATION WITH BRAINSTORM =====================================================
%  ==============================================================================================

%% ===== TEST: REMESH A REAL HEAD SURFACE =====
% Smooth BEM surfaces can be split into patches that gmsh cannot parametrize (ICBM152 outer skull, 40 degrees)
function test_remesh_head_surface(ctx)
    iSubject = CreateHeadSubject('HeadRemesh');
    sSubject = bst_get('Subject', iSubject);
    sSurf = in_tess_bst(sSubject.Surface(sSubject.iOuterSkull).FileName);
    StlFile = bst_fullfile(ctx.TestDir, 'outerskull.stl');
    bst_gmsh('WriteStl', StlFile, sSurf.Vertices, sSurf.Faces);
    [Vertices, Faces, strWarning] = process_fem_mesh_gmsh('RemeshStl', StlFile, 2.5, 40);
    assert(size(Faces,1) > 1000, 'Remeshed outer skull has too few faces.');
    [isOk, errMsg] = bst_gmsh('CheckSurfaces', struct('Vertices', Vertices, 'Faces', Faces, 'Label', 'skull'));
    assert(isOk, ['Remeshed outer skull is not closed: ' errMsg]);
    fprintf('      Remesh warning: "%s"\n', strWarning);
end

%% ===== TEST: GMSH METHOD IN PROCESS_FEM_MESH =====
function test_fem_mesh_method(ctx)
    global GlobalData;
    iSubject = CreateHeadSubject('HeadGmsh');
    sSubject = bst_get('Subject', iSubject);
    nSurfBefore = length(sSubject.Surface);
    bst_report('Reset');
    bst_process('CallProcess', 'process_fem_mesh', [], [], ...
        'subjectname', 'HeadGmsh', ...
        'method',      'gmsh', ...
        'maxvol',      0.03);
    sSubject = bst_get('Subject', iSubject);
    assert(length(sSubject.Surface) == nSurfBefore + 1, 'process_fem_mesh (gmsh) did not add a FEM mesh.');
    FemMat = load(file_fullpath(sSubject.Surface(end).FileName), 'TissueLabels', 'Comment');
    assert(isequal(FemMat.TissueLabels, {'brain', 'skull', 'scalp'}), ['Wrong tissue labels: ' strjoin(FemMat.TissueLabels, ', ')]);
    assert(~isempty(strfind(FemMat.Comment, 'gmsh')), ['Wrong comment: ' FemMat.Comment]);
    % Warnings of the mesher in the process report: surface remeshed without sharp edges (ICBM152 outer skull), maxvol ignored
    Reports = GlobalData.ProcessReports.Reports;
    strWarnings = strjoin(Reports(strcmpi(Reports(:,1), 'warning'), 4)', ' | ');
    assert(~isempty(strfind(strWarnings, 'sharp edges')), ['gmsh warnings not reported: ' strWarnings]);
    assert(~isempty(strfind(strWarnings, 'maxvol')), ['Ignored option maxvol not reported: ' strWarnings]);
end

%% ===== TEST: REAL HEAD, COMPARISON WITH ISO2MESH (REPORT ONLY) =====
function test_real_head_vs_iso2mesh(ctx)
    iSubject = CreateHeadSubject('HeadCompare');
    sSubject = bst_get('Subject', iSubject);
    BemFiles = {sSubject.Surface([sSubject.iInnerSkull, sSubject.iOuterSkull, sSubject.iScalp]).FileName};
    Methods = {'gmsh', 'iso2mesh-2021'};
    for iMethod = 1:length(Methods)
        tic;
        if strcmp(Methods{iMethod}, 'gmsh')
            [FemFile, errMsg] = process_fem_mesh_gmsh('Compute', iSubject, BemFiles, [], 0);
            assert(~isempty(FemFile), ['gmsh failed on the real head: ' errMsg]);
        else
            [isInstalled, errInstall] = bst_plugin('Install', 'iso2mesh', 0);
            if ~isInstalled
                fprintf('      iso2mesh not available, comparison skipped: %s\n', errInstall);
                continue;
            end
            OPTIONS = process_fem_mesh('GetDefaultOptions');
            OPTIONS.Method   = 'iso2mesh-2021';
            OPTIONS.BemFiles = BemFiles;
            [isOk, errMsg] = process_fem_mesh('Compute', iSubject, [], 0, OPTIONS);
            if ~isOk
                fprintf('      iso2mesh failed, comparison skipped: %s\n', errMsg);
                continue;
            end
            sSubject = bst_get('Subject', iSubject);
            FemFile = sSubject.Surface(end).FileName;
        end
        tRun = toc;
        FemMat = load(file_fullpath(FemFile));
        Q = bst_gmsh('MeshQuality', FemMat.Vertices, [FemMat.Elements, FemMat.Tissue]);
        fprintf('      %-14s %8d nodes %9d elements %7.1f s\n', Methods{iMethod}, size(FemMat.Vertices,1), size(FemMat.Elements,1), tRun);
        for t = 1:length(Q.Tissue)
            fprintf('         %-8s %9d elem   quality min %.3f mean %.3f   edge %.2f mm\n', FemMat.TissueLabels{Q.Tissue(t).Label}, ...
                    Q.Tissue(t).nElem, Q.Tissue(t).MinGamma, Q.Tissue(t).MeanGamma, Q.Tissue(t).MeanEdge * 1000);
        end
    end
end


%% ==============================================================================================
%  ===== HELPERS ================================================================================
%  ==============================================================================================

%% ===== NESTED SPHERES =====
function Surfs = GetSphereSurfs(Radii, Labels, nVert)
    if (nargin < 3) || isempty(nVert)
        nVert = 642;
    end
    Surfs = repmat(struct('Vertices', [], 'Faces', [], 'Label', ''), 1, length(Radii));
    for i = 1:length(Radii)
        [Surfs(i).Vertices, Surfs(i).Faces] = bst_gmsh('Sphere', Radii(i), nVert);
        Surfs(i).Label = Labels{i};
    end
end

%% ===== SUBJECT WITH SPHERE SURFACES =====
% Create a subject with three nested spheres saved as inner skull, outer skull and scalp
function [iSubject, SurfFiles] = CreateSphereSubject(SubjectName)
    [sSubject, iSubject] = db_add_subject(SubjectName, [], 0, 0);
    SubjDir = bst_fileparts(file_fullpath(sSubject.FileName));
    Radii = [0.07, 0.08, 0.09];
    Types = {'InnerSkull', 'OuterSkull', 'Scalp'};
    Names = {'bem_innerskull', 'bem_outerskull', 'bem_head'};
    SurfFiles = cell(1, 3);
    for i = 1:3
        sSurf = db_template('surfacemat');
        [sSurf.Vertices, sSurf.Faces] = bst_gmsh('Sphere', Radii(i), 642);
        sSurf.Comment = Names{i};
        FileName = bst_fullfile(SubjDir, ['tess_' Names{i} '.mat']);
        bst_save(FileName, sSurf, 'v7');
        db_add_surface(iSubject, FileName, sSurf.Comment, Types{i});
        SurfFiles{i} = file_short(FileName);
    end
end

%% ===== SUBJECT WITH ICBM152 ANATOMY AND BEM SURFACES =====
function iSubject = CreateHeadSubject(SubjectName)
    [sSubject, iSubject] = db_add_subject(SubjectName, [], 0, 0);
    sTemplates = bst_get('AnatomyDefaults');
    db_set_template(iSubject, sTemplates(strcmpi({sTemplates.Name}, 'ICBM152')), 0);
    bst_process('CallProcess', 'process_generate_bem', [], [], ...
        'subjectname', SubjectName, ...
        'nscalp',      1922, ...
        'nouter',      1922, ...
        'ninner',      1922, ...
        'thickness',   4, ...
        'method',      'brainstorm');
    sSubject = bst_get('Subject', iSubject);
    assert(~isempty(sSubject.iInnerSkull) && ~isempty(sSubject.iOuterSkull) && ~isempty(sSubject.iScalp), 'BEM surfaces not created.');
end

%% ===== TWO ADJACENT CUBES =====
% Tetrahedral mesh of two cubes of side L sharing a face: cube 1 = tissue 1, cube 2 = tissue 2
function [node, elem] = GetTwoCubesMesh(L)
    [x, y, z] = ndgrid(0:2, 0:1, 0:1);
    node = [x(:), y(:), z(:)];
    findNode = @(p) find(all(abs(bst_bsxfun(@minus, node, p)) < 1e-9, 2));
    elem = zeros(0, 5);
    P = perms(1:3);
    for iCube = 1:2
        for iPerm = 1:size(P,1)
            v = [iCube - 1, 0, 0];
            tet = findNode(v);
            for k = 1:3
                v(P(iPerm,k)) = v(P(iPerm,k)) + 1;
                tet(end+1) = findNode(v);
            end
            elem(end+1,:) = [tet, iCube];
        end
    end
    node = node .* L;
    elem = bst_gmsh('FixOrientation', node, elem);
end

%% ===== FAST MESHING OPTIONS =====
% Coarse sizes to keep the tests short
function OPTIONS = GetFastOptions()
    OPTIONS = process_fem_mesh_gmsh('GetDefaultOptions');
    OPTIONS.GlobalSize = 6;
    for f = fieldnames(OPTIONS.TissueSizes)'
        OPTIONS.TissueSizes.(f{1}) = 6;
    end
end

%% ===== ENCLOSED VOLUME =====
function vol = EnclosedVolume(Vertices, Faces)
    vol = abs(sum(dot(Vertices(Faces(:,1),:), cross(Vertices(Faces(:,2),:), Vertices(Faces(:,3),:), 2), 2)) / 6);
end

%% ===== ASSERT ERROR =====
% Check that a function raises an error whose message contains a given text
function AssertError(fcn, strExpected)
    try
        fcn();
    catch e
        assert(~isempty(strfind(e.message, strExpected)), ['Unexpected error message: ' e.message]);
        return;
    end
    error(['No error raised (expected: "' strExpected '").']);
end

%% ===== READ ASCII STL VERTICES =====
function Vert = ReadStlVertices(StlFile)
    strStl = fileread(StlFile);
    tok = regexp(strStl, 'vertex\s+(\S+)\s+(\S+)\s+(\S+)', 'tokens');
    Vert = str2double(vertcat(tok{:}));
end

%% ===== SIGNED VOLUME OF A TRIANGLE SOUP =====
function V = SignedVolume(Vert)
    a = Vert(1:3:end,:);
    b = Vert(2:3:end,:);
    c = Vert(3:3:end,:);
    V = sum(dot(a, cross(b, c, 2), 2)) / 6;
end

%% ===== WRITE TEXT FILE =====
function FileName = WriteText(FileName, strText)
    fid = fopen(FileName, 'w');
    fwrite(fid, strText);
    fclose(fid);
end
