function test_gmsh(TestDir, TestNames)
% TEST_GMSH: Unit and integration tests for the gmsh mesh generation plugin.
%
% USAGE:  test_gmsh(TestDir, TestNames='all')
%
% INPUTS:
%    - TestDir   : Folder where the test database is created (deleted and re-created)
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
BrainstormDbDir = fullfile(TestDir, 'brainstorm_db');
if isfolder(BrainstormDbDir)
    rmdir(BrainstormDbDir, 's');
end
mkdir(BrainstormDbDir);
% Start Brainstorm without GUI, if it is not already running
if ~brainstorm('status')
    bst_startup(BrainstormHomeDir, -1, BrainstormDbDir);
end
% Create test protocol
ProtocolName = 'TestGmsh';
gui_brainstorm('DeleteProtocol', ProtocolName);
gui_brainstorm('CreateProtocol', ProtocolName, 0, 0, BrainstormDbDir);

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


%% ===== TEST LIST =====
function AllTests = GetTestList()
    AllTests = {'install', 'run_spaces', 'run_error'};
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
    ver = bst_gmsh('Version');
    assert(~isempty(regexp(ver, '^\d+\.\d+\.\d+', 'once')), ['Unexpected gmsh version: ' ver]);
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


%% ==============================================================================================
%  ===== HELPERS ================================================================================
%  ==============================================================================================

%% ===== WRITE TEXT FILE =====
function FileName = WriteText(FileName, strText)
    fid = fopen(FileName, 'w');
    fwrite(fid, strText);
    fclose(fid);
end
