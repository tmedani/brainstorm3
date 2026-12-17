function varargout = bst_gmsh( varargin )
% BST_GMSH: Low-level interface with the gmsh mesh generator (https://gmsh.info)
%
% USAGE:              exe = bst_gmsh('GetExe')
%                     ver = bst_gmsh('Version')
%           [status, log] = bst_gmsh('Run', GeoFile, ExtraArgs='')
%
% NOTES:
%    - gmsh is called through its command-line binary, distributed with the Brainstorm plugin "gmsh".
%    - The .geo scripts are executed with -parse_and_exit: they must contain their own "Mesh" and "Save" commands.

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


%% ===== GET EXECUTABLE =====
% USAGE:  [exe, LibDir] = bst_gmsh('GetExe')
function [exe, LibDir] = GetExe()
    % Install/load plugin
    [isInstalled, errMsg] = bst_plugin('Install', 'gmsh', 0);
    if ~isInstalled
        error(['Could not install or load plugin gmsh: ' 10 errMsg]);
    end
    PlugDesc = bst_plugin('GetInstalled', 'gmsh');
    % Executable name
    if ispc
        exeName = 'gmsh.exe';
    else
        exeName = 'gmsh';
    end
    % Look for the executable in the plugin folder (the SDK is extracted in a versioned subfolder)
    exe = bst_fullfile(PlugDesc.Path, PlugDesc.SubFolder, 'bin', exeName);
    if ~file_exist(exe)
        exeList = dir(bst_fullfile(PlugDesc.Path, '**', 'bin', exeName));
        if isempty(exeList)
            error(['gmsh executable not found in plugin folder: ' PlugDesc.Path]);
        end
        exe = bst_fullfile(exeList(1).folder, exeList(1).name);
    end
    % Shared libraries are in the "lib" folder next to "bin"
    LibDir = bst_fullfile(bst_fileparts(bst_fileparts(exe)), 'lib');
    % Make sure the binary is executable
    if ~ispc
        [st, attr] = fileattrib(exe);
        if st && ~attr.UserExecute
            fileattrib(exe, '+x');
        end
    end
end


%% ===== VERSION =====
function ver = Version()
    [status, log] = ExecGmsh('-version');
    if (status ~= 0)
        error(['Could not execute gmsh: ' 10 log]);
    end
    % Keep only the version number (last non-empty line)
    lines = strtrim(strsplit(strtrim(log), {char(10), char(13)}));
    ver = lines{end};
end


%% ===== RUN SCRIPT =====
% USAGE:  [status, log] = bst_gmsh('Run', GeoFile, ExtraArgs='')
function [status, log] = Run(GeoFile, ExtraArgs)
    if (nargin < 2) || isempty(ExtraArgs)
        ExtraArgs = '';
    end
    % Run from the folder of the script, so that relative paths in the script work
    [GeoDir, fBase, fExt] = bst_fileparts(GeoFile);
    curDir = pwd;
    cleanDir = onCleanup(@() cd(curDir));
    cd(GeoDir);
    % Execute gmsh
    [status, log] = ExecGmsh(['"' fBase fExt '" -nopopup -parse_and_exit ' ExtraArgs]);
    % Check for errors: non-zero status, or lines reported as errors by gmsh
    errLines = regexp(log, '^Error[^\n]*', 'match', 'lineanchors');
    if (status ~= 0) || ~isempty(errLines)
        logLines = strsplit(strtrim(log), char(10));
        logLines = logLines(max(1, end-29):end);
        error(['gmsh failed (status ' num2str(status) ') on script:' 10 GeoFile 10 10 ...
               'Last lines of the gmsh log:' 10 strjoin(logLines, char(10))]);
    end
end


%% ===== EXECUTE GMSH =====
% Call the gmsh binary with the shared libraries in the system path
function [status, log] = ExecGmsh(strArgs)
    [exe, LibDir] = GetExe();
    % Add the library folder to the system search path for this call
    if ispc
        envVar = 'PATH';
        sep = ';';
    elseif ismac
        envVar = 'DYLD_LIBRARY_PATH';
        sep = ':';
    else
        envVar = 'LD_LIBRARY_PATH';
        sep = ':';
    end
    prevEnv = getenv(envVar);
    cleanEnv = onCleanup(@() setenv(envVar, prevEnv));
    setenv(envVar, [LibDir sep prevEnv]);
    % Execute command line (stderr redirected to stdout)
    [status, log] = system(['"' exe '" ' strArgs ' 2>&1']);
end
