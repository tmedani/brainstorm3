function test_gmsh(TestDir, TestNames)
% TEST_GMSH: Unit and integration tests for the gmsh mesh generation plugin.
%
% USAGE:  test_gmsh(TestDir, TestNames='all')
%
% INPUTS:
%    - TestDir   : Folder where the tests create a new sub-folder "test_gmsh_<id>" for the test database and
%                  the temporary files (deleted at the end of the run)
%    - TestNames : Name or cell array of names of tests to run (without the "test_" prefix), or 'all'
%
% EXAMPLE (headless):
%    Start Matlab in the brainstorm3 folder, then:
%    matlab -batch "addpath('toolbox/script'); test_gmsh(fullfile(tempdir, 'bst_test_gmsh'), 'all')"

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
ProtocolName = ['TestGmsh_' strrep(RunName, 'test_gmsh_', '')];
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
isSkipped = false(1, length(TestNames));
for iTest = 1:length(TestNames)
    tStart = tic;
    try
        feval(['test_' TestNames{iTest}], ctx);
        fprintf('PASS %s (%.1f s)\n', TestNames{iTest}, toc(tStart));
    catch e
        if strcmp(e.identifier, 'test_gmsh:Skipped')
            isSkipped(iTest) = 1;
            fprintf('SKIP %s: %s\n', TestNames{iTest}, e.message);
            continue;
        end
        isFailed(iTest) = 1;
        fprintf('FAIL %s: %s\n', TestNames{iTest}, e.message);
        for iStack = 1:min(length(e.stack), 5)
            fprintf('       at %s (line %d)\n', e.stack(iStack).name, e.stack(iStack).line);
        end
    end
end
fprintf('\ntest_gmsh: %d passed, %d failed, %d skipped\n', nnz(~isFailed & ~isSkipped), nnz(isFailed), nnz(isSkipped));
if any(isFailed)
    error('test_gmsh: %d test(s) failed: %s', nnz(isFailed), strjoin(TestNames(isFailed), ', '));
end
end


%% ===== PREPARE FOLDER OF THE RUN =====
% Creates a new empty folder TestDir/test_gmsh_<unique id> for the test database and the temporary files
% Existing folders are never deleted
function RunDir = PrepareRunDir(TestDir)
    [tmp, UniqueId] = fileparts(tempname(TestDir));
    RunDir = fullfile(TestDir, ['test_gmsh_' UniqueId]);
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
    AllTests = {'db_guard', 'protocol_guard', 'install', 'run_spaces', 'run_error', 'find_exe', 'run_folder', 'quote_path', 'startup_error', ...
                'stl_roundtrip', 'check_surfaces', 'check_crossing', 'read_msh', 'orientation_quality', ...
                'mesh_spheres', 'mesh_seam', 'user_options', 'tissue_sizes', 'graded_refine', 'graded_refine_far', 'graded_refine_surface', ...
                'algorithms', 'reject_bad_input', ...
                'missing_layer', 'remesh_crossing', 'export_msh', 'order2', ...
                'compute_db', 'default_anat', 'process_pipeline', 'parse_tissue_sizes', ...
                'mixed_subjects', 'duplicate_labels', 'csf_label', 'tmp_dir', ...
                'remesh_surface', 'refine_fem', 'refine_reject_nonnested', ...
                'refine_factor', 'refine_tissue_order', 'refine_reject_hexa', 'refine_readonly', ...
                'estimate_elements', 'tissue_labels_override', 'panel_smoke', ...
                'remesh_head_surface', 'fem_mesh_method', 'duneuro_forward', 'real_head_vs_iso2mesh'};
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
    assert(isequal(PlugDesc.MinMatlabVer, 801), 'Minimum Matlab version of the plugin is not R2013a (801).');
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

%% ===== TEST: TEMPORARY FOLDER =====
% Each call creates a new empty folder
function test_tmp_dir(ctx)
    TmpDir1 = process_fem_mesh_gmsh('NewTmpDir');
    TmpDir2 = process_fem_mesh_gmsh('NewTmpDir');
    cleanTmp = onCleanup(@() cellfun(@(d) file_delete(d, 1, 1), {TmpDir1, TmpDir2}));
    assert(isdir(TmpDir1) && isdir(TmpDir2) && ~strcmp(TmpDir1, TmpDir2), 'No new temporary folder for each call.');
    assert((length(dir(TmpDir1)) == 2) && (length(dir(TmpDir2)) == 2), 'Temporary folder not empty.');
end


%% ===== TEST: CSF RENAMED INTO BRAIN ONLY IF THERE IS NOTHING INSIDE =====
function test_csf_label(ctx)
    [sSubject, iSubject] = db_add_subject('CsfLabel', [], 0, 0);
    SurfFiles = SaveSphereSurfaces(iSubject, sSubject);
    % Inner skull, outer skull, scalp: the inner skull limits the brain
    [Surfs, errMsg] = process_fem_mesh_gmsh('LoadSurfaces', iSubject, SurfFiles);
    assert(isempty(errMsg) && isequal({Surfs.Label}, {'brain', 'skull', 'scalp'}), ['Wrong labels: ' strjoin({Surfs.Label}, ', ')]);
    % Surface "Parenchyma" inside the inner skull: the layer between them is CSF
    sSurf = db_template('surfacemat');
    [sSurf.Vertices, sSurf.Faces] = bst_gmsh('Sphere', 0.06, 642);
    sSurf.Comment = 'Parenchyma';
    ParFile = bst_fullfile(bst_fileparts(file_fullpath(sSubject.FileName)), 'tess_parenchyma.mat');
    bst_save(ParFile, sSurf, 'v7');
    db_add_surface(iSubject, ParFile, sSurf.Comment, 'Other');
    [Surfs, errMsg] = process_fem_mesh_gmsh('LoadSurfaces', iSubject, [{file_short(ParFile)}, SurfFiles]);
    assert(isempty(errMsg) && isequal({Surfs.Label}, {'parenchyma', 'csf', 'skull', 'scalp'}), ['CSF layer renamed: ' strjoin({Surfs.Label}, ', ')]);
    % Surface "CSF" (ventricles) inside the gray matter: not renamed
    SubjDir = bst_fileparts(file_fullpath(sSubject.FileName));
    NewFiles = {};
    for Surf = {'CSF', 0.05; 'Cortex', 0.06}'
        sSurf = db_template('surfacemat');
        [sSurf.Vertices, sSurf.Faces] = bst_gmsh('Sphere', Surf{2}, 642);
        sSurf.Comment = Surf{1};
        NewFiles{end+1} = bst_fullfile(SubjDir, ['tess_layer' num2str(length(NewFiles) + 1) '.mat']);
        bst_save(NewFiles{end}, sSurf, 'v7');
        db_add_surface(iSubject, NewFiles{end}, sSurf.Comment, 'Other');
    end
    [Surfs, errMsg] = process_fem_mesh_gmsh('LoadSurfaces', iSubject, [cellfun(@file_short, NewFiles, 'UniformOutput', 0), SurfFiles]);
    assert(isempty(errMsg) && isequal({Surfs.Label}, {'csf', 'gray', 'csf', 'skull', 'scalp'}), ['CSF inside the gray matter renamed: ' strjoin({Surfs.Label}, ', ')]);
end

%% ===== TEST: ELEMENT SIZES PER TISSUE TYPED AS TEXT =====
function test_parse_tissue_sizes(ctx)
    [S, errMsg] = process_fem_mesh_gmsh('ParseTissueSizes', 'brain=3.5, Skull = 2.5,scalp=4');
    assert(isempty(errMsg) && isequal(S, struct('brain', 3.5, 'skull', 2.5, 'scalp', 4)), ['Valid sizes rejected: ' errMsg]);
    [S, errMsg] = process_fem_mesh_gmsh('ParseTissueSizes', '');
    assert(isempty(errMsg) && isempty(fieldnames(S)), 'Empty string should give no sizes.');
    BadList = {'brain=1e-3, scalp=3', 'skull=-2', 'brain=0', 'brain=2..5', 'brain 2', 'brain=2; skull=3', 'brain=2, brain=3', ',', 'brain=3,', ',brain=3'};
    for i = 1:length(BadList)
        [S, errMsg] = process_fem_mesh_gmsh('ParseTissueSizes', BadList{i});
        assert(~isempty(errMsg), ['Invalid sizes accepted: "' BadList{i} '"']);
    end
end

%% ===== TEST: A DATABASE FOLDER NOT CREATED BY THE TESTS IS NEVER DELETED =====
function test_db_guard(ctx)
    GuardDir = tempname(ctx.TestDir);
    % Folder with user data in the test folder (e.g. database of an earlier version of the tests): never modified
    UserFile = fullfile(GuardDir, 'brainstorm_db_test_gmsh', 'Protocol01', 'data.mat');
    mkdir(fileparts(UserFile));
    fid = fopen(UserFile, 'w'); fclose(fid);
    % Each run creates a new empty folder
    RunDir1 = PrepareRunDir(GuardDir);
    RunDir2 = PrepareRunDir(GuardDir);
    assert(isdir(RunDir1) && isdir(RunDir2) && ~strcmp(RunDir1, RunDir2), 'No new folder for each run.');
    assert(length(dir(RunDir1)) == 2, 'Folder of the run not empty.');
    assert(exist(UserFile, 'file') == 2, 'User data deleted.');
    rmdir(GuardDir, 's');
end

%% ===== TEST: THE TEST PROTOCOL HAS ITS OWN NAME AND ITS OWN FOLDER =====
% A protocol of the user with any name is never deleted or modified by the tests
function test_protocol_guard(ctx)
    sProtocol = bst_get('ProtocolInfo');
    assert(strcmp(sProtocol.Comment, ctx.ProtocolName) && strncmp(ctx.ProtocolName, 'TestGmsh_', 9), ['Test protocol without a unique name: ' sProtocol.Comment]);
    DbDir = file_win2unix(ctx.DbDir);
    assert(strncmp(file_win2unix(sProtocol.SUBJECTS), [DbDir '/'], length(DbDir) + 1), 'Test protocol outside of its own database folder.');
    % Temporary files of the tests: in the folder created by this run
    [tmp, RunName] = fileparts(ctx.TestDir);
    assert(strncmp(RunName, 'test_gmsh_', 10) && strncmp(DbDir, file_win2unix(ctx.TestDir), length(ctx.TestDir)), ['Temporary files outside of the folder of the run: ' ctx.TestDir]);
    % Protocols deleted at the end only if they are in the folder of the run
    assert(IsRunProtocol(ctx.ProtocolName, ctx.TestDir), 'Test protocol not recognized as a protocol of the run.');
    % Protocols created by this test in a new folder: deleted only if they are in the given folder
    GuardDir = tempname;
    assert(~exist(GuardDir, 'file'), ['Folder already exists: ' GuardDir]);
    [tmp, GuardName] = fileparts(GuardDir);
    GuardName = ['TestGmshGuard_' GuardName];
    UpName = [GuardName '_up'];
    assert(isempty(bst_get('Protocol', GuardName)) && isempty(bst_get('Protocol', UpName)), ['A protocol "' GuardName '" already exists.']);
    mkdir(fullfile(GuardDir, 'other'));
    mkdir(fullfile(GuardDir, 'run'));
    mkdir(fullfile(GuardDir, 'up'));
    cleanGuard = onCleanup(@() DeleteGuardProtocols({GuardName, UpName}, GuardDir));
    gui_brainstorm('CreateProtocol', GuardName, 0, 0, fullfile(GuardDir, 'other'));
    gui_brainstorm('CreateProtocol', UpName, 0, 0, fullfile(GuardDir, 'run', '..', 'up'));
    gui_brainstorm('SetCurrentProtocol', bst_get('Protocol', ctx.ProtocolName));
    assert(IsRunProtocol(GuardName, GuardDir), 'Protocol in the folder not recognized.');
    assert(~IsRunProtocol(GuardName, ctx.TestDir) && ~IsRunProtocol('DoesNotExist', ctx.TestDir), 'Protocol outside of the folder of the run recognized as a protocol of the run.');
    % Folder followed by "..": not in the folder
    assert(~IsRunProtocol(UpName, fullfile(GuardDir, 'run')), 'Protocol in "<folder>/../up" recognized as a protocol of the folder.');
end

% Delete the protocols and the new folder created by test_protocol_guard
function DeleteGuardProtocols(GuardNames, GuardDir)
    for i = 1:length(GuardNames)
        if IsRunProtocol(GuardNames{i}, GuardDir)
            gui_brainstorm('DeleteProtocol', GuardNames{i});
        end
    end
    if isdir(GuardDir)
        rmdir(GuardDir, 's');
    end
end

%% ===== TEST: PATH WITH SPACES =====
function test_run_spaces(ctx)
    GeoDir = fullfile(ctx.TestDir, 'dir with space');
    if ~isdir(GeoDir)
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


%% ===== TEST: LOCATION OF THE EXECUTABLE =====
% SDK in a versioned subfolder, next to other folders
function test_find_exe(ctx)
    PlugDir = tempname(ctx.TestDir);
    cleanDir = onCleanup(@() rmdir(PlugDir, 's'));
    mkdir(fullfile(PlugDir, 'a_other', 'bin'));
    assert(isempty(bst_gmsh('FindExe', PlugDir, '', 'gmsh_test')), 'Executable found in an empty folder.');
    mkdir(fullfile(PlugDir, 'gmsh-4-sdk', 'bin'));
    ExeFile = WriteText(fullfile(PlugDir, 'gmsh-4-sdk', 'bin', 'gmsh_test'), 'test');
    assert(file_compare(bst_gmsh('FindExe', PlugDir, '', 'gmsh_test'), ExeFile), 'Executable not found in the versioned folder.');
    assert(file_compare(bst_gmsh('FindExe', PlugDir, 'gmsh-4-sdk', 'gmsh_test'), ExeFile), 'Executable not found in the plugin subfolder.');
end

%% ===== TEST: THE CURRENT FOLDER IS NOT CHANGED =====
% On Windows, Matlab can lock a folder that was the current folder: the temporary folder is then not deleted
function test_run_folder(ctx)
    GeoDir = tempname(ctx.TestDir);
    mkdir(GeoDir);
    cleanDir = onCleanup(@() rmdir(GeoDir, 's'));
    curDir = pwd;
    % Script executed with its full path: files read and saved relatively to the folder of the script
    [Vertices, Faces] = bst_gmsh('Sphere', 0.08, 42);
    bst_gmsh('WriteStl', fullfile(GeoDir, 'folder.stl'), Vertices, Faces);
    GeoFile = WriteText(fullfile(GeoDir, 'folder.geo'), ['Mesh.MshFileVersion = 4.1;' 10 'Merge "folder.stl";' 10 'Save "folder.msh";' 10]);
    [status, log] = bst_gmsh('Run', GeoFile, '');
    assert(~isempty(strfind(log, GeoFile)), ['gmsh not called with the full path of the script: ' log]);
    [node, elem, tri] = bst_gmsh('ReadMsh', fullfile(GeoDir, 'folder.msh'));
    assert(size(tri,1) == size(Faces,1), 'Relative paths are not relative to the folder of the script.');
    assert(strcmp(pwd, curDir), 'The current folder was changed.');
end

%% ===== TEST: SPECIAL CHARACTERS IN THE PATHS =====
function test_quote_path(ctx)
    assert(strcmp(bst_gmsh('QuotePath', 'C:\My $dir\a.geo', 1), '"C:\My $dir\a.geo"'), 'Windows: wrong quotes.');
    assert(strcmp(bst_gmsh('QuotePath', '/home/my $dir/a.geo', 0), '''/home/my $dir/a.geo'''), 'Unix: "$" not protected.');
    assert(strcmp(bst_gmsh('QuotePath', '/home/l''eeg/a.geo', 0), '''/home/l''\''''eeg/a.geo'''), 'Unix: quote not protected.');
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
    msg = bst_gmsh('GetStartupError', 137, 'zsh: Killed: 9');
    assert(~isempty(strfind(msg, 'xattr')), 'macOS: quarantine hint missing for a killed program.');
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
    [tmp, d] = bst_nearest(Vertices * 1000, StlVert, 1, 0);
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
    % Triangle and the same triangle reversed: each edge is shared by two faces, but there is no volume
    SurfsFlat = struct('Vertices', [0 0 0; 1 0 0; 0 1 0] * 0.01, 'Faces', [1 2 3; 1 3 2], 'Label', 'flat');
    [isOk, errMsg] = bst_gmsh('CheckSurfaces', SurfsFlat);
    assert(~isOk && ~isempty(strfind(errMsg, 'duplicated')), ['Duplicated faces not detected: ' errMsg]);
    [isOk, errMsg] = bst_gmsh('CheckSurfaces', struct('Vertices', zeros(0,3), 'Faces', zeros(0,3), 'Label', 'empty'));
    assert(~isOk && ~isempty(strfind(errMsg, 'empty')), ['Empty surface not detected: ' errMsg]);
    % Small cube inside a large cube, touching it with a coplanar face
    [V1, F1] = GetCubeSurface([0.02 0.03 0], 0.02);
    [V2, F2] = GetCubeSurface([0 0 0], 0.1);
    [isOk, errMsg] = bst_gmsh('CheckSurfaces', struct('Vertices', {V1, V2}, 'Faces', {F1, F2}, 'Label', {'brain', 'scalp'}));
    assert(~isOk, 'Coplanar contact between two surfaces not detected.');
    [V1, F1] = GetCubeSurface([0.02 0.03 0.01], 0.02);
    [isOk, errMsg] = bst_gmsh('CheckSurfaces', struct('Vertices', {V1, V2}, 'Faces', {F1, F2}, 'Label', {'brain', 'scalp'}));
    assert(isOk, ['Nested cubes rejected: ' errMsg]);
    % Inward-oriented surfaces
    SurfsInward = Surfs;
    for i = 1:3
        SurfsInward(i).Faces = Surfs(i).Faces(:, [1 3 2]);
    end
    [isOk, errMsg, SurfsChecked] = bst_gmsh('CheckSurfaces', SurfsInward);
    assert(isOk, ['Inward-oriented nested spheres rejected: ' errMsg]);
    assert(isequal(SurfsChecked(1).Faces, SurfsInward(1).Faces), 'Orientation of the checked surface changed.');
    % Inconsistent orientation: one face reversed
    SurfsFlip = Surfs;
    SurfsFlip(2).Faces(1,:) = SurfsFlip(2).Faces(1, [1 3 2]);
    [isOk, errMsg] = bst_gmsh('CheckSurfaces', SurfsFlip);
    assert(~isOk && ~isempty(strfind(errMsg, 'orientation')), ['Inconsistent orientation of the faces not detected: ' errMsg]);
    % Unwelded vertices (each face has its own three vertices): the checked surface has merged vertices
    SurfsDup = Surfs;
    SurfsDup(1).Vertices = Surfs(1).Vertices(Surfs(1).Faces', :);
    SurfsDup(1).Faces = reshape(1:numel(Surfs(1).Faces), 3, [])';
    [isOk, errMsg, SurfsChecked] = bst_gmsh('CheckSurfaces', SurfsDup);
    assert(isOk, ['Surface with duplicated vertices rejected: ' errMsg]);
    assert(size(SurfsChecked(1).Vertices, 1) == size(Surfs(1).Vertices, 1), 'Checked surface returned without merging the vertices.');
    % Copies of the same vertex 0.6 micrometer apart, on both sides of a multiple of 1 micrometer: merged
    SurfsSeam = SurfsDup;
    nVert = size(SurfsSeam(1).Vertices, 1);
    SurfsSeam(1).Vertices(1:2:nVert, 1) = SurfsSeam(1).Vertices(1:2:nVert, 1) + 3e-7;
    SurfsSeam(1).Vertices(2:2:nVert, 1) = SurfsSeam(1).Vertices(2:2:nVert, 1) - 3e-7;
    [isOk, errMsg, SurfsChecked] = bst_gmsh('CheckSurfaces', SurfsSeam);
    assert(isOk && (size(SurfsChecked(1).Vertices, 1) == size(Surfs(1).Vertices, 1)), ['Copies of vertices closer than 1 micrometer not merged: ' errMsg]);
    % Many vertices with the same X (flat face): no comparison of all the pairs
    [Y, Z] = meshgrid((0:199) * 1e-3, (0:199) * 1e-3);
    Vertices = [zeros(numel(Y), 1), Y(:), Z(:)];
    Vertices = [Vertices; Vertices(1,:) + [0, 5e-7, 0]];
    tStart = tic;
    [VertWeld, FacesWeld] = bst_gmsh('WeldVertices', Vertices, [1 2 40001]);
    assert(toc(tStart) < 10, sprintf('Merge of the vertices too slow: %.1f s', toc(tStart)));
    assert((size(VertWeld, 1) == 40000) && isequal(FacesWeld, [1 2 1]), 'Wrong merge of the vertices of a flat face.');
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
    % Binary files and other versions of the format are rejected
    MshFile = WriteText(fullfile(ctx.TestDir, 'binary.msh'), strrep(strMsh, '4.1 0 8', '4.1 1 8'));
    AssertError(@() bst_gmsh('ReadMsh', MshFile), 'version 4.1 ASCII expected');
    MshFile = WriteText(fullfile(ctx.TestDir, 'version.msh'), strrep(strMsh, '4.1 0 8', '4.2 0 8'));
    AssertError(@() bst_gmsh('ReadMsh', MshFile), 'version 4.1 ASCII expected');
    % Very large node tags: no table of the size of the largest tag
    MshFile = WriteText(fullfile(ctx.TestDir, 'tags.msh'), regexprep(strMsh, '\<17\>', '900000000017'));
    [node, elem] = bst_gmsh('ReadMsh', MshFile);
    assert(isequal(elem(3,1:4), [2 6 7 8]), 'Large node tags not remapped to indices.');
    % Physical groups (section $Entities): the tissue is the physical tag of the volume, not its entity tag
    strEntities = strjoin({'$Entities', '0 0 0 2', '1 0 0 0 1 1 1 1 7 0', '2 0 0 0 2 2 2 1 9 0', '$EndEntities', '$Nodes'}, char(10));
    MshFile = WriteText(fullfile(ctx.TestDir, 'entities_text.msh'), strrep(strMsh, '$Nodes', strrep(strEntities, '$EndEntities', ['garbage' char(10) '$EndEntities'])));
    AssertError(@() bst_gmsh('ReadMsh', MshFile), 'incomplete section $Entities');
    MshFile = WriteText(fullfile(ctx.TestDir, 'entities_nan.msh'), strrep(strMsh, '$Nodes', strrep(strEntities, '1 1 7 0', '1 1 NaN 0')));
    AssertError(@() bst_gmsh('ReadMsh', MshFile), 'non-finite value in section $Entities');
    MshFile = WriteText(fullfile(ctx.TestDir, 'physical.msh'), strrep(strMsh, '$Nodes', strEntities));
    [node, elem] = bst_gmsh('ReadMsh', MshFile);
    assert(isequal(elem(:,5)', [7 7 9]), 'Physical groups not used as tissue labels.');
    % Incomplete files: missing section, missing node, duplicated node tag
    MshFile = WriteText(fullfile(ctx.TestDir, 'noelem.msh'), strMsh(1:strfind(strMsh, '$Elements')-1));
    AssertError(@() bst_gmsh('ReadMsh', MshFile), 'missing section $Elements');
    MshFile = WriteText(fullfile(ctx.TestDir, 'truncated.msh'), strrep(strMsh, [char(10) '0 0 2' char(10) '$EndNodes'], [char(10) '$EndNodes']));
    AssertError(@() bst_gmsh('ReadMsh', MshFile), 'incomplete section $Nodes');
    MshFile = WriteText(fullfile(ctx.TestDir, 'duptag.msh'), strrep(strMsh, [char(10) '14' char(10)], [char(10) '13' char(10)]));
    AssertError(@() bst_gmsh('ReadMsh', MshFile), 'duplicated node tags');
    MshFile = WriteText(fullfile(ctx.TestDir, 'nelem.msh'), strrep(strMsh, ['$Elements' char(10) '3 4 1 4'], ['$Elements' char(10) '3 5 1 5']));
    AssertError(@() bst_gmsh('ReadMsh', MshFile), 'incomplete section $Elements');
    MshFile = WriteText(fullfile(ctx.TestDir, 'text.msh'), strrep(strMsh, [char(10) '$EndElements'], [char(10) 'garbage' char(10) '$EndElements']));
    AssertError(@() bst_gmsh('ReadMsh', MshFile), 'incomplete section $Elements');
    MshFile = WriteText(fullfile(ctx.TestDir, 'nan.msh'), strrep(strMsh, [char(10) '1 1 1' char(10)], [char(10) 'NaN 1 1' char(10)]));
    AssertError(@() bst_gmsh('ReadMsh', MshFile), 'non-finite value in section $Nodes');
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

%% ===== TEST: SURFACE WITH VERTICES NOT MERGED =====
% Copies of the same vertex less than 1 micrometer apart: the surface written for gmsh is the checked surface
function test_mesh_seam(ctx)
    Surfs = GetSphereSurfs([0.07, 0.08, 0.09], {'brain', 'skull', 'scalp'});
    % Inner surface: each face has its own three vertices, up to 0.9 micrometers from the other copies
    V = round(Surfs(1).Vertices ./ 1e-6) .* 1e-6;
    F = Surfs(1).Faces;
    nFaces = size(F, 1);
    Surfs(1).Vertices = V(reshape(F', [], 1), :) + repmat(repmat([-4.5; 0; 4.5] .* 1e-7, nFaces, 1), 1, 3);
    Surfs(1).Faces = reshape(1:3*nFaces, 3, [])';
    % Surfaces meshed without remeshing them first
    OPTIONS = GetFastOptions();
    OPTIONS.Remesh = 0;
    [node, elem, TissueLabels, Q] = process_fem_mesh_gmsh('MeshSurfaces', Surfs, OPTIONS);
    assert(isequal(unique(elem(:,5))', 1:3), 'Wrong tissue labels.');
    volExpected = EnclosedVolume(V, F);
    assert(abs(Q.Tissue(1).TotalVolume - volExpected) / volExpected < 0.02, 'Wrong volume of the inner tissue.');
end

%% ===== TEST: OPTIONS SAVED BY THE USER IN GMSH ARE NOT USED =====
function test_user_options(ctx)
    % Options file of a user: binary output, second-order elements, coordinates scaled
    HomeDir = tempname(ctx.TestDir);
    mkdir(HomeDir);
    cleanDir = onCleanup(@() rmdir(HomeDir, 's'));
    strOptions = sprintf('Mesh.Binary = 1;\nMesh.ElementOrder = 2;\nMesh.ScalingFactor = 1000;\n');
    WriteText(fullfile(HomeDir, 'gmsh-options'), strOptions);    % Windows
    WriteText(fullfile(HomeDir, '.gmsh-options'), strOptions);   % Linux and macOS
    EnvVars = {'GMSH_HOME', 'HOME', 'APPDATA'};
    prevEnv = cellfun(@getenv, EnvVars, 'UniformOutput', 0);
    cleanEnv = onCleanup(@() cellfun(@setenv, EnvVars, prevEnv));
    for i = 1:length(EnvVars)
        setenv(EnvVars{i}, HomeDir);
    end
    % Volume mesh (with surface remeshing)
    Surfs = GetSphereSurfs([0.07, 0.08, 0.09], {'brain', 'skull', 'scalp'});
    [node, elem, TissueLabels, Q] = process_fem_mesh_gmsh('MeshSurfaces', Surfs, GetFastOptions());
    volExpected = EnclosedVolume(Surfs(3).Vertices, Surfs(3).Faces);
    assert(abs(sum([Q.Tissue.TotalVolume]) - volExpected) / volExpected < 0.02, 'Wrong volume of the mesh.');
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
    % Elements smaller far from the points, or a refinement size larger than all the tissue sizes
    OPTIONS.RefineDistMax = 10;
    OPTIONS.RefineMax = 0.5;
    AssertError(@() process_fem_mesh_gmsh('MeshSurfaces', Surfs, OPTIONS), 'smaller than');
    OPTIONS.RefineMax = [];
    OPTIONS.RefineMin = 20;
    AssertError(@() process_fem_mesh_gmsh('MeshSurfaces', Surfs, OPTIONS), 'smaller than');
    OPTIONS.RefineMin = Inf;
    AssertError(@() process_fem_mesh_gmsh('MeshSurfaces', Surfs, OPTIONS), 'Graded refinement');
    % Missing value, or several values
    OPTIONS.RefineMin = 2;
    OPTIONS.RefineDistMax = [];
    AssertError(@() process_fem_mesh_gmsh('MeshSurfaces', Surfs, OPTIONS), 'Graded refinement');
    OPTIONS.RefineDistMax = [10, 20];
    AssertError(@() process_fem_mesh_gmsh('MeshSurfaces', Surfs, OPTIONS), 'Graded refinement');
end

%% ===== TEST: GRADED REFINEMENT OF THE SURFACES =====
function test_graded_refine_surface(ctx)
    Surfs = GetSphereSurfs([0.07, 0.08, 0.09], {'brain', 'skull', 'scalp'}, 2562);
    OPTIONS = GetFastOptions();
    % Reference: no refinement
    [node, elem] = process_fem_mesh_gmsh('MeshSurfaces', Surfs, OPTIONS);
    [tmp, edgeFar0] = GetScalpEdges(node, elem);
    % Refinement around one point of the scalp, as for an electrode
    OPTIONS.RefineVertices = [0, 0, 0.09];
    OPTIONS.RefineMin      = 1.5;
    OPTIONS.RefineDistMin  = 8;
    OPTIONS.RefineDistMax  = 25;
    for alg = {'delaunay', 'hxt'}
        OPTIONS.Algorithm = alg{1};
        [node, elem] = process_fem_mesh_gmsh('MeshSurfaces', Surfs, OPTIONS);
        [edgeNear, edgeFar] = GetScalpEdges(node, elem);
        assert(edgeNear < 1.3 * OPTIONS.RefineMin, sprintf('Scalp triangles not refined (%s): edge %.2f mm (target %.2f mm).', alg{1}, edgeNear, OPTIONS.RefineMin));
        assert(abs(edgeFar / edgeFar0 - 1) < 0.1, sprintf('Scalp triangles changed far from the point (%s): edge %.2f mm instead of %.2f mm.', alg{1}, edgeFar, edgeFar0));
    end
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
    % Copy of the .msh file impossible: reported
    TmpFile = WriteText(fullfile(ctx.TestDir, 'export.msh'), 'test');
    errMsg = process_fem_mesh_gmsh('SaveMsh', TmpFile, fullfile(ctx.TestDir, 'missing_folder', 'tess_fem.mat'));
    assert(~isempty(strfind(errMsg, '.msh')), ['Export error not reported: ' errMsg]);
    % Refine with export: .msh saved next to the new FEM file
    [iSubject, SurfFiles] = CreateSphereSubject('SpheresExport');
    FemFile = process_fem_mesh_gmsh('Compute', iSubject, SurfFiles, GetFastOptions(), 0);
    NewFem = process_fem_mesh_gmsh('RefineFem', FemFile, struct('RefineFactor', 1, 'ExportMsh', 1));
    [FemDir, FemBase] = bst_fileparts(file_fullpath(NewFem));
    assert(exist(bst_fullfile(FemDir, [FemBase '.msh']), 'file') == 2, 'Refine with gmsh: .msh file not exported.');
    nTmpEnd = length(dir(bst_fullfile(bst_get('BrainstormTmpDir'), 'gmsh*')));
    assert(nTmpEnd == nTmpBefore, 'Temporary files left after Refine with gmsh.');
    % Temporary files kept: the .msh file is also kept in the temporary folder
    OPTIONS = GetFastOptions();
    OPTIONS.ExportMsh = 1;
    OPTIONS.KeepTmp   = 1;
    TmpBefore = dir(bst_fullfile(bst_get('BrainstormTmpDir'), 'gmsh*'));
    FemFile = process_fem_mesh_gmsh('Compute', iSubject, SurfFiles, OPTIONS, 0);
    TmpAfter = dir(bst_fullfile(bst_get('BrainstormTmpDir'), 'gmsh*'));
    KeptName = setdiff({TmpAfter.name}, {TmpBefore.name});
    assert(length(KeptName) == 1, 'Temporary folder not kept.');
    KeptDir = bst_fullfile(bst_get('BrainstormTmpDir'), KeptName{1});
    cleanKept = onCleanup(@() file_delete(KeptDir, 1, 1));
    assert(file_exist(bst_fullfile(KeptDir, 'mesh.msh')), 'The .msh file was deleted from the folder to keep.');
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

%% ===== TEST: SUBJECT USING THE DEFAULT ANATOMY =====
% The mesh belongs to the default anatomy, shared by the subjects: it must be registered there
function test_default_anat(ctx)
    ProtocolName = bst_get('ProtocolInfo');
    ProtocolName = ProtocolName.Comment;
    cleanProtocol = onCleanup(@() DeleteTestProtocol([ctx.ProtocolName 'Default'], ProtocolName, ctx.TestDir));
    gui_brainstorm('CreateProtocol', [ctx.ProtocolName 'Default'], 1, 0, ctx.DbDir);
    % Three spheres in the default anatomy
    sDefault = bst_get('Subject', 0);
    SurfFiles = SaveSphereSurfaces(0, sDefault);
    % Two subjects using the default anatomy
    [sSubject, iSubject1] = db_add_subject('SubjectA', [], 1, 0);
    [sSubject, iSubject2] = db_add_subject('SubjectB', [], 1, 0);
    [FemFile, errMsg] = process_fem_mesh_gmsh('Compute', iSubject1, SurfFiles, GetFastOptions(), 0);
    assert(~isempty(FemFile), ['Meshing failed: ' errMsg]);
    for iSubject = [0, iSubject1, iSubject2]
        sSubject = bst_get('Subject', iSubject);
        assert(~isempty(sSubject.iFEM) && file_compare(sSubject.Surface(sSubject.iFEM).FileName, FemFile), sprintf('Subject #%d: the new mesh is not the default FEM mesh.', iSubject));
    end
    % The subject itself has no surface
    ProtocolSubjects = bst_get('ProtocolSubjects');
    assert(isempty(ProtocolSubjects.Subject(iSubject1).Surface), 'Mesh registered in the subject instead of the default anatomy.');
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
    % Position in the menu "Import anatomy" not shared with another process
    sProcGmsh = process_fem_mesh_gmsh('GetDescription');
    sProcDti  = process_dwi2dti('GetDescription');
    assert(sProcGmsh.Index ~= sProcDti.Index, 'Same index as process_dwi2dti.');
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
    % Cortex: the remeshed surface has no registration and no atlas, the default cortex is not changed
    CortexFile = bst_fullfile(bst_fileparts(file_fullpath(SurfFiles{1})), 'tess_cortex_test.mat');
    sSurf = in_tess_bst(SurfFiles{1});
    bst_save(CortexFile, struct('Vertices', sSurf.Vertices, 'Faces', sSurf.Faces, 'Comment', 'cortex'), 'v7');
    db_add_surface(iSubject, CortexFile, 'cortex', 'Cortex');
    process_fem_mesh_gmsh('RemeshSurface', file_short(CortexFile), 4, 40);
    sSubject = bst_get('Subject', iSubject);
    assert(file_compare(sSubject.Surface(sSubject.iCortex).FileName, file_short(CortexFile)), 'The default cortex was replaced with the remeshed surface.');
    % Same after reloading the subject: the type of a surface is then detected from its file name
    db_reload_subjects(iSubject);
    sSubject = bst_get('Subject', iSubject);
    assert(nnz(strcmpi({sSubject.Surface.SurfaceType}, 'Cortex')) == 1, 'The remeshed surface is a cortex after reloading the subject.');
    % Scalp: the type is kept
    NewFile = process_fem_mesh_gmsh('RemeshSurface', SurfFiles{3}, 4, 40);
    db_reload_subjects(iSubject);
    [sSubject, iSubject, iSurface] = bst_get('SurfaceFile', NewFile);
    assert(strcmpi(sSubject.Surface(iSurface).SurfaceType, 'Scalp'), 'The type of the remeshed scalp is not kept.');
    % Surface of type Other: the tissue is still detected from the comment of the remeshed surface
    for Label = {'skull', 'scalp'}
        OtherFile = bst_fullfile(bst_fileparts(file_fullpath(SurfFiles{2})), ['tess_other_' Label{1} '.mat']);
        sSurf = in_tess_bst(SurfFiles{2});
        bst_save(OtherFile, struct('Vertices', sSurf.Vertices, 'Faces', sSurf.Faces, 'Comment', Label{1}), 'v7');
        db_add_surface(iSubject, OtherFile, Label{1}, 'Other');
        NewFile = process_fem_mesh_gmsh('RemeshSurface', file_short(OtherFile), 6, 40);
        [Surfs, errMsg] = process_fem_mesh_gmsh('LoadSurfaces', iSubject, {NewFile});
        assert(isempty(errMsg) && strcmpi(Surfs(1).Label, Label{1}), ['Remeshed surface "' Label{1} '" (type Other) read as tissue "' Surfs(1).Label '".']);
    end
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
    AssertError(@() process_fem_mesh_gmsh('RemeshSurface', SurfFiles{3}, 4, 40), 'read-only');
    [NewFem, errMsg] = process_fem_mesh_gmsh('Compute', iSubject, SurfFiles, GetFastOptions(), 0);
    assert(isempty(NewFem) && ~isempty(strfind(errMsg, 'read-only')), ['Compute in a read-only database: ' errMsg]);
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
    % Distance range starting at 0 is accepted
    ctrl.jTextRefDistMin.setText('0');
    OPTIONS = panel_femgmsh('GetOptions', ctrl);
    assert(OPTIONS.RefineDistMin == 0, 'Distance 0 rejected.');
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
    % Options of the other methods are not checked (Zeffiro resolution out of range)
    bst_process('CallProcess', 'process_fem_mesh', [], [], ...
        'subjectname',       'HeadGmsh', ...
        'method',            'gmsh', ...
        'maxvol',            0.03, ...
        'zefMeshResolution', 10);
    sSubject = bst_get('Subject', iSubject);
    assert(length(sSubject.Surface) == nSurfBefore + 1, 'process_fem_mesh (gmsh) did not add a FEM mesh.');
    FemMat = load(file_fullpath(sSubject.Surface(end).FileName), 'TissueLabels', 'Comment', 'History');
    assert(isequal(FemMat.TissueLabels, {'brain', 'skull', 'scalp'}), ['Wrong tissue labels: ' strjoin(FemMat.TissueLabels, ', ')]);
    assert(~isempty(strfind(FemMat.Comment, 'gmsh')), ['Wrong comment: ' FemMat.Comment]);
    % History: options used by gmsh
    assert(any(strcmpi(FemMat.History(:,2), 'process_fem_mesh_gmsh')), 'Options of gmsh not saved in the history of the FEM mesh.');
    % Warnings in the process report: maxvol ignored
    Reports = GlobalData.ProcessReports.Reports;
    strWarnings = strjoin(Reports(strcmpi(Reports(:,1), 'warning'), 4)', ' | ');
    assert(~isempty(strfind(strWarnings, 'maxvol')), ['Ignored option maxvol not reported: ' strWarnings]);
    % Read-only database
    bst_set('ReadOnly', 1);
    cleanRO = onCleanup(@() bst_set('ReadOnly', 0));
    OPTIONS = process_fem_mesh('GetDefaultOptions');
    OPTIONS.Method = 'gmsh';
    [isOk, errMsg] = process_fem_mesh('Compute', iSubject, [], 0, OPTIONS);
    assert(~isOk && ~isempty(strfind(errMsg, 'read-only')), ['process_fem_mesh (gmsh) in a read-only database: ' errMsg]);
end

%% ===== TEST: EEG FORWARD MODEL WITH DUNEURO =====
% Leadfield computed by DUNEuro on a gmsh mesh of three spheres, compared with the analytical solution
function test_duneuro_forward(ctx)
    if isempty(bst_plugin('GetInstalled', 'duneuro'))
        error('test_gmsh:Skipped', 'plugin duneuro not installed.');
    end
    % FEM mesh
    [iSubject, SurfFiles] = CreateSphereSubject('SpheresDuneuro');
    OPTIONS = GetFastOptions();
    OPTIONS.LayerSizes = [6, 3.5, 5];
    [FemFile, errMsg] = process_fem_mesh_gmsh('Compute', iSubject, SurfFiles, OPTIONS, 0);
    assert(~isempty(FemFile), ['Meshing failed: ' errMsg]);
    % Electrodes on the outer sphere, dipoles in the inner sphere
    Radii = [0.07, 0.08, 0.09];
    Cond  = [0.33, 0.0042, 0.33];
    [ElecLoc, tmp] = bst_gmsh('Sphere', Radii(3), 12);
    GridLoc = [0 0 0.01; 0 0 0.03; 0.02 0.02 0.03; 0 -0.05 0; 0.055 0 0];
    nElec = size(ElecLoc, 1);
    Channel = repmat(db_template('channeldesc'), 1, nElec);
    for i = 1:nElec
        Channel(i).Name = sprintf('E%02d', i);
        Channel(i).Type = 'EEG';
        Channel(i).Loc  = ElecLoc(i,:)';
    end
    % DUNEuro
    cfg = duneuro_defaults();
    cfg.Interactive   = 0;
    cfg.EEGMethod     = 'duneuro';
    cfg.MEGMethod     = '';
    cfg.ECOGMethod    = '';
    cfg.SEEGMethod    = '';
    cfg.Channel       = Channel;
    cfg.iEeg          = 1:nElec;
    cfg.iMeg          = [];
    cfg.iEcog         = [];
    cfg.iSeeg         = [];
    cfg.FemFile       = FemFile;
    cfg.FemCond       = Cond;
    cfg.FemSelect     = [1 1 1];
    cfg.UseTensor     = 0;
    cfg.HeadModelType = 'volume';
    cfg.GridLoc       = GridLoc;
    [Gain, errMsg] = bst_duneuro(cfg);
    assert(isempty(errMsg) && isequal(size(Gain), [nElec, 3 * size(GridLoc,1)]), ['DUNEuro failed: ' errMsg]);
    % Analytical solution (average reference)
    GainRef = bst_eeg_sph(GridLoc, ElecLoc, [0 0 0], Radii, Cond);
    Gain    = bst_bsxfun(@minus, Gain,    mean(Gain, 1));
    GainRef = bst_bsxfun(@minus, GainRef, mean(GainRef, 1));
    % Relative error and magnitude ratio of each dipole
    normGain = sqrt(sum(Gain.^2, 1));
    normRef  = sqrt(sum(GainRef.^2, 1));
    RDM = sqrt(sum((bst_bsxfun(@rdivide, Gain, normGain) - bst_bsxfun(@rdivide, GainRef, normRef)).^2, 1));
    MAG = normGain ./ normRef;
    fprintf('      DUNEuro / analytical: RDM max %.3f, MAG %.3f - %.3f\n', max(RDM), min(MAG), max(MAG));
    assert(max(RDM) < 0.05, sprintf('Topographies different from the analytical solution: RDM %.3f.', max(RDM)));
    assert(all(abs(MAG - 1) < 0.05), sprintf('Magnitudes different from the analytical solution: MAG %.3f - %.3f.', min(MAG), max(MAG)));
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
                error('test_gmsh:Skipped', 'iso2mesh not available, comparison skipped: %s', errInstall);
            end
            OPTIONS = process_fem_mesh('GetDefaultOptions');
            OPTIONS.Method   = 'iso2mesh-2021';
            OPTIONS.BemFiles = BemFiles;
            [isOk, errMsg] = process_fem_mesh('Compute', iSubject, [], 0, OPTIONS);
            if ~isOk
                error('test_gmsh:Skipped', 'iso2mesh failed, comparison skipped: %s', errMsg);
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
    SurfFiles = SaveSphereSurfaces(iSubject, sSubject);
end

%% ===== SAVE SPHERE SURFACES =====
function SurfFiles = SaveSphereSurfaces(iSubject, sSubject)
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

%% ===== DELETE TEST PROTOCOL =====
% Delete a protocol created by a test and select the main test protocol again
function DeleteTestProtocol(ProtocolName, MainProtocol, RunDir)
    if IsRunProtocol(ProtocolName, RunDir)
        gui_brainstorm('DeleteProtocol', ProtocolName);
    end
    gui_brainstorm('SetCurrentProtocol', bst_get('Protocol', MainProtocol));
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

%% ===== CUBE SURFACE =====
function [Vertices, Faces] = GetCubeSurface(Origin, L)
    [x, y, z] = ndgrid(0:1, 0:1, 0:1);
    Vertices = bst_bsxfun(@plus, [x(:), y(:), z(:)] .* L, Origin);
    Faces = convhulln(Vertices);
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

%% ===== EDGES OF THE SCALP TRIANGLES =====
% Median edge length (mm) of the outer surface of the mesh, near (< 7 mm) and far (> 40 mm) from the point [0, 0, 90] mm
function [edgeNear, edgeFar] = GetScalpEdges(node, elem)
    [Vertices, Faces] = process_fem_mesh_gmsh('GetBoundarySurface', node, elem);
    edges = unique(sort([Faces(:,[1 2]); Faces(:,[2 3]); Faces(:,[3 1])], 2), 'rows');
    P1 = Vertices(edges(:,1),:) * 1000;
    P2 = Vertices(edges(:,2),:) * 1000;
    len  = sqrt(sum((P1 - P2).^2, 2));
    dist = sqrt(sum(bst_bsxfun(@minus, (P1 + P2) / 2, [0 0 90]).^2, 2));
    edgeNear = median(len(dist < 7));
    edgeFar  = median(len(dist > 40));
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
