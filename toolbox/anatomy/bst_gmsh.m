function varargout = bst_gmsh( varargin )
% BST_GMSH: Low-level interface with the gmsh mesh generator (https://gmsh.info)
%
% USAGE:              exe = bst_gmsh('GetExe')
%                     ver = bst_gmsh('Version')
%           [status, log] = bst_gmsh('Run', GeoFile, ExtraArgs='')
%                  errMsg = bst_gmsh('GetStartupError', status, log)          % Explain why gmsh could not start ('' if it started)
%                    str = bst_gmsh('QuotePath', FileName, isWin=ispc)         % File name protected for a system command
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
    exe = FindExe(PlugDesc.Path, PlugDesc.SubFolder, exeName);
    if isempty(exe)
        error(['gmsh executable not found in plugin folder: ' PlugDesc.Path]);
    end
    % Shared libraries are in the "lib" folder next to "bin"
    LibDir = bst_fullfile(bst_fileparts(bst_fileparts(exe)), 'lib');
    % Make sure the binary is executable
    if ~ispc
        [st, attr] = fileattrib(exe);
        if st && ~attr.UserExecute
            [st, errMsg] = fileattrib(exe, '+x');
            if ~st
                error(['gmsh is not executable, and its permissions cannot be changed: ' exe 10 errMsg]);
            end
        end
    end
end


%% ===== FIND EXECUTABLE =====
% Look for bin/gmsh in: the subfolder of the plugin, the plugin folder, the folders of the SDK (gmsh-version-sdk)
function exe = FindExe(PlugDir, SubFolder, exeName)
    listDir = dir(bst_fullfile(PlugDir, 'gmsh-*'));
    for SdkDir = [{SubFolder, ''}, {listDir.name}]
        exe = bst_fullfile(PlugDir, SdkDir{1}, 'bin', exeName);
        if file_exist(exe)
            return;
        end
    end
    exe = '';
end


%% ===== VERSION =====
function ver = Version()
    [status, log] = ExecGmsh('-version');
    if (status ~= 0)
        error(['Could not execute gmsh: ' 10 log]);
    end
    % Keep only the version number (last non-empty line)
    lines = strtrim(regexp(strtrim(log), '[\r\n]+', 'split'));
    ver = lines{end};
end


%% ===== RUN SCRIPT =====
% USAGE:  [status, log] = bst_gmsh('Run', GeoFile, ExtraArgs='')
function [status, log] = Run(GeoFile, ExtraArgs)
    if (nargin < 2) || isempty(ExtraArgs)
        ExtraArgs = '';
    end
    % Execute gmsh: the relative paths in the script are relative to the folder of the script
    % (do not change the current folder: on Windows, Matlab could lock the folder, which could not be deleted afterwards)
    [status, log] = ExecGmsh([QuotePath(GeoFile) ' -nopopup -parse_and_exit ' ExtraArgs]);
    % gmsh could not start (missing system libraries)
    errStartup = GetStartupError(status, log);
    if ~isempty(errStartup)
        error(errStartup);
    end
    % Check for errors: non-zero status, or lines reported as errors by gmsh
    errLines = regexp(log, '^Error[^\n]*', 'match', 'lineanchors');
    if (status ~= 0) || ~isempty(errLines)
        logLines = regexp(strtrim(log), '\n', 'split');
        logLines = logLines(max(1, end-29):end);
        error(['gmsh failed (status ' num2str(status) ') on script:' 10 GeoFile 10 10 ...
               'Last lines of the gmsh log:' 10 strjoin(logLines, char(10))]);
    end
end


%% ===== EXECUTE GMSH =====
% Call the gmsh binary with the shared libraries in the system path
function [status, log] = ExecGmsh(strArgs)
    [exe, LibDir] = GetExe();
    % Library search path for this call
    %  - Windows: the DLL is found through the PATH
    %  - Linux: only the plugin library folder, to avoid loading the libraries of Matlab (e.g. an older libstdc++)
    %  - macOS: the binary finds its library with its rpath (@executable_path/../lib)
    if ispc
        envVar = 'PATH';
        newEnv = [LibDir ';' getenv('PATH')];
    elseif ismac
        envVar = 'DYLD_LIBRARY_PATH';
        newEnv = [LibDir ':' getenv('DYLD_LIBRARY_PATH')];
    else
        envVar = 'LD_LIBRARY_PATH';
        newEnv = LibDir;
    end
    prevEnv = getenv(envVar);
    cleanEnv = onCleanup(@() setenv(envVar, prevEnv));
    setenv(envVar, newEnv);
    % Options saved by the user in gmsh (file gmsh-options or .gmsh-options in GMSH_HOME, APPDATA or HOME) are not used:
    % GMSH_HOME is the folder of the SDK, which has no options file (otherwise: binary output, second-order elements...)
    prevHome = getenv('GMSH_HOME');
    cleanHome = onCleanup(@() setenv('GMSH_HOME', prevHome));
    setenv('GMSH_HOME', bst_fileparts(LibDir));
    % Execute command line (stderr redirected to stdout)
    [status, log] = system([QuotePath(exe) ' ' strArgs ' 2>&1']);
end


%% ===== QUOTE PATH =====
% Protect a file name in a system command (Linux/macOS: "$" is interpreted between double quotes, not between single quotes)
function str = QuotePath(FileName, isWin)
    if (nargin < 2) || isempty(isWin)
        isWin = ispc;
    end
    if isWin
        str = ['"' FileName '"'];
    else
        str = ['''' strrep(FileName, '''', '''\''''') ''''];
    end
end


%% ===== STARTUP ERRORS =====
% Explain why the gmsh binary could not start; returns '' if gmsh started
function errMsg = GetStartupError(status, log)
    errMsg = '';
    if (status == 0)
        return;
    end
    strHelp = [10 10 'See the gmsh plugin requirements: doc/plugins/gmsh_readme.txt'];
    % Linux: missing shared library
    libName = regexp(log, 'error while loading shared libraries: ([^:\s]+)', 'tokens', 'once');
    if ~isempty(libName)
        errMsg = ['gmsh could not start: the system library "' libName{1} '" is missing.' 10 10 ...
                  'Install the libraries required by gmsh, then try again:' 10 ...
                  '  Ubuntu/Debian:      sudo apt install libglu1-mesa libxft2 libgomp1 libxcursor1 libxinerama1 libfontconfig1' 10 ...
                  '  Fedora/RHEL/Rocky:  sudo dnf install mesa-libGLU libXft libgomp libXcursor libXinerama fontconfig' strHelp];
        return;
    end
    % Linux: system C/C++ libraries too old
    verName = regexp(log, 'version `((GLIBC|GLIBCXX|CXXABI)_[\d\.]+)''? not found', 'tokens', 'once');
    if ~isempty(verName)
        errMsg = ['gmsh could not start: the system C/C++ libraries are too old (' verName{1} ' not found).' 10 ...
                  'gmsh requires glibc >= 2.23 and libstdc++ from GCC >= 5 (e.g. Ubuntu >= 16.04, RHEL/Rocky >= 8).' strHelp];
        return;
    end
    % macOS: library not loaded, or binary blocked
    libName = regexp(log, 'Library not loaded: (\S+)', 'tokens', 'once');
    if ~isempty(libName) || ~isempty(strfind(log, 'cannot be opened because')) || ~isempty(strfind(lower(log), 'killed'))
        if isempty(libName)
            libName = {'gmsh'};
        end
        errMsg = ['gmsh could not start: "' libName{1} '" could not be loaded.' 10 10 ...
                  'If macOS blocked the downloaded files, remove the quarantine flag, then try again:' 10 ...
                  '  xattr -dr com.apple.quarantine ' QuotePath(bst_fullfile(bst_get('UserPluginsDir'), 'gmsh'), 0) 10 ...
                  'Otherwise, reinstall the plugin: bst_plugin(''Uninstall'', ''gmsh''); bst_plugin(''Install'', ''gmsh'', 1)' strHelp];
        return;
    end
    % Windows: DLL not found (STATUS_DLL_NOT_FOUND = 0xC0000135) or not a valid image
    if ispc || (status == -1073741515)
        if any(status == [-1073741515, -1073741701, 3221225781, 3221225595])
            errMsg = ['gmsh could not start: the DLL gmsh-4.15.dll could not be loaded.' 10 ...
                      'Reinstall the plugin: bst_plugin(''Uninstall'', ''gmsh''); bst_plugin(''Install'', ''gmsh'', 1)' strHelp];
        end
        return;
    end
    % Unix: binary not found or not executable
    if any(status == [126, 127])
        errMsg = ['gmsh could not start (status ' num2str(status) '): the binary is missing or not executable.' 10 ...
                  'Reinstall the plugin: bst_plugin(''Uninstall'', ''gmsh''); bst_plugin(''Install'', ''gmsh'', 1)' 10 10 'gmsh output:' 10 strtrim(log) strHelp];
    end
end
