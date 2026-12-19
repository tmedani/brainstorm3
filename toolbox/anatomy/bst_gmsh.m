function varargout = bst_gmsh( varargin )
% BST_GMSH: Low-level interface with the gmsh mesh generator (https://gmsh.info)
%
% USAGE:              exe = bst_gmsh('GetExe')
%                     ver = bst_gmsh('Version')
%           [status, log] = bst_gmsh('Run', GeoFile, ExtraArgs='')
%                  errMsg = bst_gmsh('GetStartupError', status, log)          % Explain why gmsh could not start ('' if it started)
%                    str = bst_gmsh('QuotePath', FileName, isWin=ispc)         % File name protected for a system command
%                           bst_gmsh('WriteStl', StlFile, Vertices, Faces)      % Vertices in meters, written in mm
% [isOk, errMsg, Surfs] = bst_gmsh('CheckSurfaces', Surfs)                    % Surfs(i): .Vertices, .Faces, .Label (inner to outer)
%       [node,elem,tri] = bst_gmsh('ReadMsh', MshFile)                         % MSH 4.1 ASCII, node in meters
%                   elem = bst_gmsh('FixOrientation', node, elem)
%           [node, elem] = bst_gmsh('RemoveUnusedNodes', node, elem)
%                      Q = bst_gmsh('MeshQuality', node, elem)
%                   hFig = bst_gmsh('ShowQuality', Q, TissueLabels)
%      [Vertices, Faces] = bst_gmsh('Sphere', Radius, nVert)                   % Icosphere (no iso2mesh)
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


%% ===== WRITE STL =====
% Write a closed surface in an ASCII STL file, in millimeters, with outward-pointing normals
function WriteStl(StlFile, Vertices, Faces)
    % Make sure the faces are oriented outwards (positive enclosed volume)
    if (GetEnclosedVolume(Vertices, Faces) < 0)
        Faces = Faces(:, [1 3 2]);
    end
    % Convert to millimeters
    Vertices = Vertices .* 1000;
    % Face normals
    a = Vertices(Faces(:,1),:);
    b = Vertices(Faces(:,2),:);
    c = Vertices(Faces(:,3),:);
    n = cross(b - a, c - a, 2);
    n = bst_bsxfun(@rdivide, n, max(sqrt(sum(n.^2, 2)), eps));
    % Write file
    fid = fopen(StlFile, 'w');
    if (fid < 0)
        error(['Cannot open file for writing: ' StlFile]);
    end
    fprintf(fid, 'solid brainstorm\n');
    fprintf(fid, ['facet normal %.9g %.9g %.9g\nouter loop\nvertex %.9g %.9g %.9g\nvertex %.9g %.9g %.9g\n' ...
                  'vertex %.9g %.9g %.9g\nendloop\nendfacet\n'], [n, a, b, c]');
    fprintf(fid, 'endsolid brainstorm\n');
    fclose(fid);
end


%% ===== CHECK SURFACES =====
% Check that all the surfaces are closed, and that each surface is strictly inside the next one
% OUTPUT: SurfsOut = surfaces with the vertices closer than 1 micrometer merged (same orientation as the input)
%                    The surfaces written for gmsh must be these surfaces: they are the surfaces that were checked
% Not checked: surfaces that cross themselves, and two parts of one surface touching at one vertex
function [isOk, errMsg, SurfsOut] = CheckSurfaces(Surfs)
    isOk = 0;
    errMsg = '';
    SurfsOut = Surfs;
    for i = 1:length(Surfs)
        if isempty(Surfs(i).Vertices) || isempty(Surfs(i).Faces)
            errMsg = ['Surface "' Surfs(i).Label '" is empty.'];
            return;
        end
        % Merge duplicated vertices
        [Vertices, Faces] = WeldVertices(Surfs(i).Vertices, Surfs(i).Faces);
        if (size(unique(sort(Faces, 2), 'rows'), 1) < size(Faces, 1))
            errMsg = ['Surface "' Surfs(i).Label '" contains duplicated faces.'];
            return;
        end
        SurfsOut(i).Vertices = Vertices;
        SurfsOut(i).Faces = Faces;
        % Closed surface: each edge must be shared by exactly two faces
        edges = [Faces(:,[1 2]); Faces(:,[2 3]); Faces(:,[3 1])];
        [tmp, tmp, iEdge] = unique(sort(edges, 2), 'rows');
        if any(accumarray(iEdge, 1) ~= 2)
            errMsg = ['Surface "' Surfs(i).Label '" is open or non-manifold (each edge must be shared by exactly two faces).'];
            return;
        end
        % Same orientation for all the faces: the two faces of an edge go through it in opposite directions
        if (size(unique(edges, 'rows'), 1) < size(edges, 1))
            errMsg = ['Surface "' Surfs(i).Label '" has faces with an inconsistent orientation.'];
            return;
        end
        % Orient the faces outwards (required by inpolyhedron)
        if (GetEnclosedVolume(Vertices, Faces) < 0)
            Faces = Faces(:, [1 3 2]);
        end
        Surfs(i).Vertices = Vertices;
        Surfs(i).Faces = Faces;
    end
    % Nesting: all the vertices of surface i must be inside surface i+1
    for i = 1:length(Surfs)-1
        isInside = inpolyhedron(Surfs(i+1).Faces, Surfs(i+1).Vertices, Surfs(i).Vertices);
        % Vertices shared by the two surfaces (touching tissues) are not strictly inside
        [tmp, dist] = bst_nearest(Surfs(i+1).Vertices, Surfs(i).Vertices, 1, 0);
        isInside(dist < 1e-9) = 0;
        if ~all(isInside)
            errMsg = sprintf('Surface "%s" is not inside surface "%s" (%d vertices outside).', ...
                             Surfs(i).Label, Surfs(i+1).Label, nnz(~isInside));
            return;
        end
        % Intersections: edges of one surface crossing or touching the faces of the other
        nCross = CountCrossings(Surfs(i).Vertices, Surfs(i).Faces, Surfs(i+1).Vertices, Surfs(i+1).Faces) + ...
                 CountCrossings(Surfs(i+1).Vertices, Surfs(i+1).Faces, Surfs(i).Vertices, Surfs(i).Faces);
        if (nCross > 0)
            errMsg = sprintf('Surfaces "%s" and "%s" intersect (%d edges cross the other surface).', ...
                             Surfs(i).Label, Surfs(i+1).Label, nCross);
            return;
        end
    end
    isOk = 1;
end


%% ===== COUNT CROSSINGS =====
% Number of edges of surface A that cross or touch a face of surface B (including its edges and vertices)
% Only the edges close to surface B are tested: distance to a face center < half edge + largest face radius
function nCross = CountCrossings(VA, FA, VB, FB)
    tol = 1e-6;
    % Edges of A
    E = unique(sort([FA(:,[1 2]); FA(:,[2 3]); FA(:,[3 1])], 2), 'rows');
    P0 = VA(E(:,1),:);
    D  = VA(E(:,2),:) - P0;
    M  = P0 + D ./ 2;
    halfLen = sqrt(sum(D.^2, 2)) ./ 2;
    % Faces of B
    C = (VB(FB(:,1),:) + VB(FB(:,2),:) + VB(FB(:,3),:)) ./ 3;
    rFace = max([sqrt(sum((VB(FB(:,1),:) - C).^2, 2)), sqrt(sum((VB(FB(:,2),:) - C).^2, 2)), sqrt(sum((VB(FB(:,3),:) - C).^2, 2))], [], 2);
    rMax = max(rFace);
    % Candidate edges: close to at least one face center
    [tmp, dist] = bst_nearest(C, M, 1, 0);
    iCand = find(dist <= halfLen + rMax);
    nCross = 0;
    nChunk = 200;
    for i0 = 1:nChunk:length(iCand)
        iEdge = iCand(i0:min(i0+nChunk-1, length(iCand)));
        % Pairs (edge, face) closer than the sum of their radii
        d2 = bsxfun(@plus, sum(M(iEdge,:).^2, 2), sum(C.^2, 2)') - 2 .* M(iEdge,:) * C';
        [ie, jf] = find(d2 <= bsxfun(@plus, halfLen(iEdge), rFace').^2);
        if isempty(ie)
            continue;
        end
        ie = iEdge(ie);
        % Segment-triangle intersection (Moller-Trumbore), including the ends of the segment and the borders of the triangle
        V0 = VB(FB(jf,1),:);
        e1 = VB(FB(jf,2),:) - V0;
        e2 = VB(FB(jf,3),:) - V0;
        dir = D(ie,:);
        h = cross(dir, e2, 2);
        a = dot(e1, h, 2);
        isValid = (abs(a) > eps);
        f = 1 ./ a;
        sv = P0(ie,:) - V0;
        u = f .* dot(sv, h, 2);
        q = cross(sv, e1, 2);
        v = f .* dot(dir, q, 2);
        t = f .* dot(e2, q, 2);
        isHit = isValid & (u >= -tol) & (v >= -tol) & (u + v <= 1 + tol) & (t >= -tol) & (t <= 1 + tol);
        nCross = nCross + length(unique(ie(isHit)));
    end
end


%% ===== READ MSH 4.1 =====
% Read the nodes, tetrahedra and triangles of an ASCII MSH 4.1 file
% OUTPUTS:
%    - node : [Nnodes x 3] coordinates in meters
%    - elem : [Ntetra x 5] node indices + label (first-order nodes only for 10-node tetra)
%    - tri  : [Ntri x 4] node indices + label
%    Label: physical tag of the entity (section $Entities), or entity tag if the entity has no physical tag
function [node, elem, tri] = ReadMsh(MshFile)
    strMsh = fileread(MshFile);
    % Check format
    strFormat = GetSection(strMsh, 'MeshFormat', MshFile);
    fileFormat = sscanf(strFormat, '%f', 2);     % Version, file type (0=ASCII, 1=binary)
    if (length(fileFormat) < 2) || (abs(fileFormat(1) - 4.1) > 1e-6) || (fileFormat(2) ~= 0)
        error(['Unsupported MSH format (version 4.1 ASCII expected): ' MshFile]);
    end
    % ===== ENTITIES =====
    % Physical tags of the surfaces and volumes (optional section)
    PhysTags = {zeros(0,2), zeros(0,2)};
    strEntities = GetSection(strMsh, 'Entities', '');
    if ~isempty(strEntities)
        [v, nRead, errRead, iNext] = sscanf(strEntities, '%f');
        if ~isempty(strtrim(strEntities(iNext:end)))
            error(['Invalid MSH file, incomplete section $Entities: ' MshFile]);
        elseif ~all(isfinite(v))
            error(['Invalid MSH file, non-finite value in section $Entities: ' MshFile]);
        end
        CheckLength(v, 4, 'Entities', MshFile);
        nEntities = v(1:4);
        p = 5;
        for dim = 0:3
            for iEnt = 1:nEntities(dim+1)
                % Point: tag x y z / Curve, surface, volume: tag minX minY minZ maxX maxY maxZ
                if (dim == 0)
                    nSkip = 4;
                else
                    nSkip = 7;
                end
                CheckLength(v, p + nSkip, 'Entities', MshFile);
                tag = v(p);
                p = p + nSkip;
                nPhys = v(p);
                CheckLength(v, p + nPhys, 'Entities', MshFile);
                if (dim >= 2) && (nPhys > 0)
                    PhysTags{dim-1}(end+1,:) = [tag, v(p+1)];
                end
                p = p + 1 + nPhys;
                if (dim > 0)            % Bounding entities
                    CheckLength(v, p, 'Entities', MshFile);
                    p = p + 1 + v(p);
                end
            end
        end
    end
    % ===== NODES =====
    v = ReadNumbers(strMsh, 'Nodes', MshFile);
    CheckLength(v, 4, 'Nodes', MshFile);
    nBlocks = v(1);
    nNodes  = v(2);
    nodeTag = zeros(nNodes, 1);
    node    = zeros(nNodes, 3);
    p = 5;
    iNode = 0;
    for iBlock = 1:nBlocks
        CheckLength(v, p + 3, 'Nodes', MshFile);
        nCoord = 3 + v(p+2) * v(p);     % Parametric coordinates: entity dimension extra values
        nInBlock = v(p+3);
        p = p + 4;
        CheckLength(v, p + nInBlock * (1 + nCoord) - 1, 'Nodes', MshFile);
        nodeTag(iNode + (1:nInBlock)) = v(p:p+nInBlock-1);
        p = p + nInBlock;
        xyz = reshape(v(p:p+nInBlock*nCoord-1), nCoord, nInBlock)';
        node(iNode + (1:nInBlock), :) = xyz(:, 1:3);
        p = p + nInBlock * nCoord;
        iNode = iNode + nInBlock;
    end
    if (iNode ~= nNodes)
        error(['Invalid MSH file, incomplete section $Nodes: ' MshFile]);
    end
    if (length(unique(nodeTag)) < nNodes)
        error(['Invalid MSH file, duplicated node tags: ' MshFile]);
    end
    node = node ./ 1000;
    % ===== ELEMENTS =====
    v = ReadNumbers(strMsh, 'Elements', MshFile);
    CheckLength(v, 4, 'Elements', MshFile);
    nBlocks = v(1);
    nElemTotal = v(2);
    nElemRead = 0;
    elem = cell(nBlocks, 1);
    tri  = cell(nBlocks, 1);
    p = 5;
    for iBlock = 1:nBlocks
        CheckLength(v, p + 3, 'Elements', MshFile);
        entityDim = v(p);
        entityTag = v(p+1);
        elemType  = v(p+2);
        nInBlock  = v(p+3);
        p = p + 4;
        nNodesElem = GetElemNodes(elemType);
        CheckLength(v, p + nInBlock * (nNodesElem + 1) - 1, 'Elements', MshFile);
        blk = reshape(v(p:p+nInBlock*(nNodesElem+1)-1), nNodesElem+1, nInBlock)';
        p = p + nInBlock * (nNodesElem + 1);
        nElemRead = nElemRead + nInBlock;
        % Label: physical tag of the entity
        if (entityDim >= 2)
            iPhys = find(PhysTags{entityDim-1}(:,1) == entityTag, 1);
            if ~isempty(iPhys)
                entityTag = PhysTags{entityDim-1}(iPhys, 2);
            end
        end
        switch (elemType)
            case {4, 11}   % 4-node and 10-node tetrahedra
                elem{iBlock} = [blk(:, 2:5), repmat(entityTag, nInBlock, 1)];
            case {2, 9}    % 3-node and 6-node triangles
                tri{iBlock} = [blk(:, 2:4), repmat(entityTag, nInBlock, 1)];
        end
    end
    % Number of elements read: must be the total in the header of the section
    if (nElemRead ~= nElemTotal) || (p <= length(v))
        error(['Invalid MSH file, incomplete section $Elements: ' MshFile]);
    end
    elem = vertcat(zeros(0,5), elem{:});
    tri  = vertcat(zeros(0,4), tri{:});
    % Replace the node tags with indices
    [isNode, elem(:,1:4)] = ismember(elem(:,1:4), nodeTag);
    [isNodeTri, tri(:,1:3)] = ismember(tri(:,1:3), nodeTag);
    if ~all(isNode(:)) || ~all(isNodeTri(:))
        error(['Invalid MSH file, some elements use undefined nodes: ' MshFile]);
    end
end

%% ===== CHECK LENGTH OF A SECTION =====
% Error if the values of a section stop before index iLast
function CheckLength(v, iLast, Name, MshFile)
    if (length(v) < iLast)
        error(['Invalid MSH file, incomplete section $' Name ': ' MshFile]);
    end
end


%% ===== FIX ORIENTATION =====
% Swap two nodes of the tetrahedra with a negative volume
% Tetrahedra with a null volume (flat elements) cannot be fixed: error
function elem = FixOrientation(node, elem)
    vol = GetTetraVolume(node, elem);
    nFlat = nnz(abs(vol) <= 1e-9 * median(abs(vol)));
    if (nFlat > 0)
        error('The mesh contains %d tetrahedra with a null volume (flat elements): try a smaller element size or another 3D algorithm.', nFlat);
    end
    iNeg = find(vol < 0);
    elem(iNeg, [3 4]) = elem(iNeg, [4 3]);
end


%% ===== REMOVE UNUSED NODES =====
function [node, elem] = RemoveUnusedNodes(node, elem)
    iUsed = unique(reshape(elem(:,1:4), [], 1));
    newIndex = zeros(size(node,1), 1);
    newIndex(iUsed) = 1:length(iUsed);
    node = node(iUsed, :);
    elem(:,1:4) = newIndex(elem(:,1:4));
end


%% ===== MESH QUALITY =====
% Volume and normalized radius ratio (gamma = 3*r_in/r_circ, 1 for a regular tetrahedron)
function Q = MeshQuality(node, elem)
    a = node(elem(:,1),:);
    b = node(elem(:,2),:) - a;
    c = node(elem(:,3),:) - a;
    d = node(elem(:,4),:) - a;
    Q.Volume = dot(b, cross(c, d, 2), 2) ./ 6;
    % Inradius: 3V / total face area
    area = @(u,v) sqrt(sum(cross(u, v, 2).^2, 2)) ./ 2;
    faceArea = area(b, c) + area(b, d) + area(c, d) + area(c - b, d - b);
    rIn = 3 .* abs(Q.Volume) ./ faceArea;
    % Circumradius: distance from the first vertex to the circumcenter
    num = bst_bsxfun(@times, sum(b.^2,2), cross(c, d, 2)) + bst_bsxfun(@times, sum(c.^2,2), cross(d, b, 2)) + bst_bsxfun(@times, sum(d.^2,2), cross(b, c, 2));
    rCirc = sqrt(sum(num.^2, 2)) ./ abs(12 .* Q.Volume);
    Q.Gamma = 3 .* rIn ./ rCirc;
    % Mean edge length per element
    edgeLen = [sqrt(sum(b.^2,2)), sqrt(sum(c.^2,2)), sqrt(sum(d.^2,2)), sqrt(sum((c-b).^2,2)), sqrt(sum((d-b).^2,2)), sqrt(sum((d-c).^2,2))];
    Q.MeanEdgeElem = mean(edgeLen, 2);
    Q.TissueOfElem = elem(:,5);
    % Statistics per tissue
    allLabels = unique(elem(:,5))';
    Q.Tissue = repmat(struct('Label', [], 'nElem', [], 'TotalVolume', [], 'MinGamma', [], 'MeanGamma', [], 'MeanEdge', []), 1, length(allLabels));
    for t = 1:length(allLabels)
        iElem = (elem(:,5) == allLabels(t));
        Q.Tissue(t).Label       = allLabels(t);
        Q.Tissue(t).nElem       = nnz(iElem);
        Q.Tissue(t).TotalVolume = sum(abs(Q.Volume(iElem)));
        Q.Tissue(t).MinGamma    = min(Q.Gamma(iElem));
        Q.Tissue(t).MeanGamma   = mean(Q.Gamma(iElem));
        Q.Tissue(t).MeanEdge    = mean(Q.MeanEdgeElem(iElem));
    end
end


%% ===== SHOW QUALITY =====
% Display the quality histograms and statistics per tissue
function hFig = ShowQuality(Q, TissueLabels)
    nTissue = length(Q.Tissue);
    hFig = figure('Name', 'FEM mesh quality (gmsh)', 'NumberTitle', 'off', 'Color', [1 1 1]);
    for t = 1:nTissue
        iLabel = Q.Tissue(t).Label;
        if (nargin >= 2) && (iLabel <= length(TissueLabels))
            strLabel = TissueLabels{iLabel};
        else
            strLabel = num2str(iLabel);
        end
        subplot(nTissue, 1, t);
        hist(Q.Gamma(GetTissueMask(Q, iLabel)), 50);
        xlim([0 1]);
        title(sprintf('%s: %d elements, %.1f cm^3, edge %.2f mm, quality min %.3f / mean %.3f', strLabel, ...
              Q.Tissue(t).nElem, Q.Tissue(t).TotalVolume * 1e6, Q.Tissue(t).MeanEdge * 1000, Q.Tissue(t).MinGamma, Q.Tissue(t).MeanGamma), ...
              'Interpreter', 'none', 'FontSize', 9);
    end
    xlabel('Normalized radius ratio (1 = regular tetrahedron)');
end


%% ===== SPHERE =====
% Icosphere: subdivided icosahedron with at least nVert vertices
function [Vertices, Faces] = Sphere(Radius, nVert)
    t = (1 + sqrt(5)) / 2;
    Vertices = [-1 t 0; 1 t 0; -1 -t 0; 1 -t 0; 0 -1 t; 0 1 t; 0 -1 -t; 0 1 -t; t 0 -1; t 0 1; -t 0 -1; -t 0 1];
    Faces = [1 12 6; 1 6 2; 1 2 8; 1 8 11; 1 11 12; 2 6 10; 6 12 5; 12 11 3; 11 8 7; 8 2 9; ...
             4 10 5; 4 5 3; 4 3 7; 4 7 9; 4 9 10; 5 10 6; 3 5 12; 7 3 11; 9 7 8; 10 9 2];
    while (size(Vertices,1) < nVert)
        % Split each edge at its middle
        edges = sort([Faces(:,[1 2]); Faces(:,[2 3]); Faces(:,[3 1])], 2);
        [uEdges, tmp, iEdge] = unique(edges, 'rows');
        nV = size(Vertices,1);
        Vertices = [Vertices; (Vertices(uEdges(:,1),:) + Vertices(uEdges(:,2),:)) ./ 2];
        nF = size(Faces,1);
        m = reshape(iEdge, nF, 3) + nV;   % Middle points of edges 12, 23, 31
        Faces = [Faces(:,1) m(:,1) m(:,3); Faces(:,2) m(:,2) m(:,1); Faces(:,3) m(:,3) m(:,2); m];
    end
    Vertices = Radius .* bst_bsxfun(@rdivide, Vertices, sqrt(sum(Vertices.^2, 2)));
end


%% ===============================================================================================
%  ===== HELPER FUNCTIONS ========================================================================
%  ===============================================================================================

%% ===== GET SECTION =====
% Text between $Name and $EndName in a MSH file
% Error if the section is missing and a file name is given, empty string otherwise
function str = GetSection(strMsh, Name, MshFile)
    iStart = strfind(strMsh, ['$' Name]);
    iEnd   = strfind(strMsh, ['$End' Name]);
    if isempty(iStart) || isempty(iEnd)
        if ~isempty(MshFile)
            error(['Invalid MSH file, missing section $' Name ': ' MshFile]);
        end
        str = '';
    else
        str = strMsh(iStart(1) + length(Name) + 1 : iEnd(1) - 1);
    end
end

%% ===== READ NUMBERS OF A SECTION =====
% All the content of the section must be numbers
function v = ReadNumbers(strMsh, Name, MshFile)
    str = GetSection(strMsh, Name, MshFile);
    [v, nRead, errRead, iNext] = sscanf(str, '%f');
    if ~isempty(strtrim(str(iNext:end)))
        error(['Invalid MSH file, incomplete section $' Name ': ' MshFile]);
    elseif ~all(isfinite(v))
        error(['Invalid MSH file, non-finite value in section $' Name ': ' MshFile]);
    end
end

%% ===== NUMBER OF NODES PER ELEMENT TYPE =====
function n = GetElemNodes(elemType)
    switch (elemType)
        case 1,  n = 2;    % 2-node line
        case 2,  n = 3;    % 3-node triangle
        case 3,  n = 4;    % 4-node quadrangle
        case 4,  n = 4;    % 4-node tetrahedron
        case 5,  n = 8;    % 8-node hexahedron
        case 6,  n = 6;    % 6-node prism
        case 8,  n = 3;    % 3-node line
        case 9,  n = 6;    % 6-node triangle
        case 11, n = 10;   % 10-node tetrahedron
        case 15, n = 1;    % 1-node point
        otherwise
            error(['Unsupported MSH element type: ' num2str(elemType)]);
    end
end

%% ===== TETRAHEDRA VOLUMES =====
function vol = GetTetraVolume(node, elem)
    a = node(elem(:,1),:);
    vol = dot(node(elem(:,2),:) - a, cross(node(elem(:,3),:) - a, node(elem(:,4),:) - a, 2), 2) ./ 6;
end

%% ===== ENCLOSED VOLUME OF A CLOSED SURFACE =====
function vol = GetEnclosedVolume(Vertices, Faces)
    vol = sum(dot(Vertices(Faces(:,1),:), cross(Vertices(Faces(:,2),:), Vertices(Faces(:,3),:), 2), 2)) ./ 6;
end

%% ===== WELD VERTICES =====
% Merge vertices closer than 1 micrometer
function [Vertices, Faces] = WeldVertices(Vertices, Faces)
    tol = 1e-6;
    % Exact copies merged first: a cube of the grid then contains only distinct positions
    [Vertices, tmp, iCopy] = unique(Vertices, 'rows', 'stable');
    Faces = reshape(iCopy(Faces), size(Faces));
    nVert = size(Vertices, 1);
    % Grid of cubes of size tol: two vertices closer than tol are in the same cube or in two neighbor cubes
    Cells = floor(Vertices ./ tol);
    [uCells, tmp, iCell] = unique(Cells, 'rows');
    Members = accumarray(iCell, (1:nVert)', [size(uCells,1), 1], @(x){x});
    % Same cube, and 13 neighbor cubes (the other 13 give the same pairs)
    [dx, dy, dz] = ndgrid(-1:1, -1:1, -1:1);
    Offsets = [dx(:), dy(:), dz(:)];
    Offsets = [0 0 0; Offsets(Offsets * [9; 3; 1] > 0, :)];
    Pairs = zeros(0, 2);
    for iOff = 1:size(Offsets, 1)
        if (iOff == 1)
            iNb = (1:size(uCells,1))';
            isNb = (cellfun(@length, Members) > 1);
        else
            [isNb, iNb] = ismember(bsxfun(@plus, uCells, Offsets(iOff,:)), uCells, 'rows');
        end
        for iCellNb = find(isNb)'
            [i1, i2] = ndgrid(Members{iCellNb}, Members{iNb(iCellNb)});
            Pairs = [Pairs; i1(:), i2(:)];
        end
    end
    Pairs = Pairs(Pairs(:,1) ~= Pairs(:,2), :);
    Pairs = Pairs(sum((Vertices(Pairs(:,1),:) - Vertices(Pairs(:,2),:)) .^ 2, 2) < tol^2, :);
    % Groups of close vertices: each vertex is replaced with the first vertex of its group
    iMap = (1:nVert)';
    while ~isempty(Pairs)
        iMin = min(iMap(Pairs(:,1)), iMap(Pairs(:,2)));
        iNew = min(iMap, accumarray(Pairs(:), [iMin; iMin], [nVert 1], @min, nVert + 1));
        iNew = iNew(iNew);
        if isequal(iNew, iMap)
            break;
        end
        iMap = iNew;
    end
    [iFirst, tmp, iMap] = unique(iMap);
    Vertices = Vertices(iFirst, :);
    Faces = reshape(iMap(Faces), size(Faces));
end

%% ===== TISSUE MASK =====
function iElem = GetTissueMask(Q, iLabel)
    iElem = (Q.TissueOfElem == iLabel);
end
