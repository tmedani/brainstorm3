function varargout = process_fem_mesh_gmsh( varargin )
% PROCESS_FEM_MESH_GMSH: Generate a tetrahedral FEM mesh from nested surfaces with gmsh.
%
% USAGE:                         OutputFiles = process_fem_mesh_gmsh('Run', sProcess, sInputs)
%                                     OPTIONS = process_fem_mesh_gmsh('GetDefaultOptions')
%                           [FemFile, errMsg] = process_fem_mesh_gmsh('Compute', iSubject, SurfFiles=[default], OPTIONS=[], isInteractive=0)
%                             [Surfs, errMsg] = process_fem_mesh_gmsh('LoadSurfaces', iSubject, SurfFiles=[default])
%        [node, elem, TissueLabels, Q, MshFile] = process_fem_mesh_gmsh('MeshSurfaces', Surfs, OPTIONS)
%
% INPUTS:
%    - Surfs   : Array of structures with fields Vertices (meters), Faces, Label, sorted from inner to outer
%    - OPTIONS : Structure of options, see GetDefaultOptions
%
% OUTPUTS:
%    - node         : [Nnodes x 3] coordinates in meters
%    - elem         : [Nelem x 5] tetrahedra (positive volume) + tissue index (1 to number of surfaces)
%    - TissueLabels : Labels of the tissues, inner to outer
%    - Q            : Quality statistics (see bst_gmsh('MeshQuality'))
%    - MshFile      : Path to the output .msh file (only kept if OPTIONS.ExportMsh or OPTIONS.KeepTmp)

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
    sProcess.Comment     = 'Generate FEM mesh (gmsh)';
    sProcess.Category    = 'Custom';
    sProcess.SubGroup    = {'Import', 'Import anatomy'};
    sProcess.Index       = 23;
    sProcess.Description = 'https://gmsh.info';
    % Definition of the input accepted by this process
    sProcess.InputTypes  = {'import'};
    sProcess.OutputTypes = {'import'};
    sProcess.nInputs     = 1;
    sProcess.nMinFiles   = 0;
    OPTIONS = GetDefaultOptions();
    % Subject name
    sProcess.options.subjectname.Comment = 'Subject name:';
    sProcess.options.subjectname.Type    = 'subjectname';
    sProcess.options.subjectname.Value   = '';
    % Info
    sProcess.options.info.Comment = ['Mesh the default inner skull, outer skull and scalp surfaces of the subject.<BR>' ...
                                     'To mesh other surfaces, right-click on them > Generate FEM mesh (gmsh).<BR><BR>'];
    sProcess.options.info.Type    = 'label';
    % Element sizes
    sProcess.options.globalsize.Comment = 'Default element size: ';
    sProcess.options.globalsize.Type    = 'value';
    sProcess.options.globalsize.Value   = {OPTIONS.GlobalSize, 'mm', 2};
    sProcess.options.tissuesizes.Comment = 'Element size per tissue (mm): ';
    sProcess.options.tissuesizes.Type    = 'text';
    sProcess.options.tissuesizes.Value   = FormatTissueSizes(OPTIONS.TissueSizes);
    % Surface remeshing
    sProcess.options.remesh.Comment = 'Remesh the input surfaces';
    sProcess.options.remesh.Type    = 'checkbox';
    sProcess.options.remesh.Value   = OPTIONS.Remesh;
    sProcess.options.featureangle.Comment = 'Remesh: preserve edges sharper than: ';
    sProcess.options.featureangle.Type    = 'value';
    sProcess.options.featureangle.Value   = {OPTIONS.FeatureAngle, 'degrees', 0};
    % Algorithm
    sProcess.options.algorithm.Comment = {'Delaunay', 'HXT (parallel)', 'Frontal', '3D algorithm: '; 'delaunay', 'hxt', 'frontal', ''};
    sProcess.options.algorithm.Type    = 'radio_linelabel';
    sProcess.options.algorithm.Value   = OPTIONS.Algorithm;
    % Optimization
    sProcess.options.optimize.Comment = 'Optimize the elements (gmsh)';
    sProcess.options.optimize.Type    = 'checkbox';
    sProcess.options.optimize.Value   = OPTIONS.Optimize;
    sProcess.options.optimizenetgen.Comment = 'Optimize the elements (Netgen)';
    sProcess.options.optimizenetgen.Type    = 'checkbox';
    sProcess.options.optimizenetgen.Value   = OPTIONS.OptimizeNetgen;
    sProcess.options.optimizepasses.Comment = 'Optimization passes: ';
    sProcess.options.optimizepasses.Type    = 'value';
    sProcess.options.optimizepasses.Value   = {OPTIONS.OptimizePasses, '', 0};
    % Threads
    sProcess.options.nthreads.Comment = 'Number of threads: ';
    sProcess.options.nthreads.Type    = 'value';
    sProcess.options.nthreads.Value   = {OPTIONS.NumThreads, '', 0};
    % Export
    sProcess.options.exportmsh.Comment = 'Save a copy of the mesh in gmsh format (.msh)';
    sProcess.options.exportmsh.Type    = 'checkbox';
    sProcess.options.exportmsh.Value   = OPTIONS.ExportMsh;
end


%% ===== FORMAT COMMENT =====
function Comment = FormatComment(sProcess) %#ok<DEFNU>
    Comment = sProcess.Comment;
end


%% ===== RUN =====
function OutputFiles = Run(sProcess, sInputs) %#ok<DEFNU>
    OutputFiles = {};
    % Get subject
    SubjectName = file_standardize(sProcess.options.subjectname.Value);
    if isempty(SubjectName)
        bst_report('Error', sProcess, [], 'Subject name is empty.');
        return;
    end
    [sSubject, iSubject] = bst_get('Subject', SubjectName);
    if isempty(iSubject)
        bst_report('Error', sProcess, [], ['Subject "' SubjectName '" does not exist.']);
        return;
    end
    % Options
    OPTIONS = GetDefaultOptions();
    OPTIONS.GlobalSize = sProcess.options.globalsize.Value{1};
    [OPTIONS.TissueSizes, errMsg] = ParseTissueSizes(sProcess.options.tissuesizes.Value);
    if ~isempty(errMsg) || isempty(OPTIONS.GlobalSize) || (OPTIONS.GlobalSize <= 0)
        bst_report('Error', sProcess, [], ['Invalid element sizes. ' errMsg]);
        return;
    end
    OPTIONS.Remesh         = sProcess.options.remesh.Value;
    OPTIONS.FeatureAngle   = sProcess.options.featureangle.Value{1};
    OPTIONS.Algorithm      = sProcess.options.algorithm.Value;
    OPTIONS.Optimize       = sProcess.options.optimize.Value;
    OPTIONS.OptimizeNetgen = sProcess.options.optimizenetgen.Value;
    OPTIONS.OptimizePasses = max(1, round(sProcess.options.optimizepasses.Value{1}));
    OPTIONS.NumThreads     = max(1, round(sProcess.options.nthreads.Value{1}));
    OPTIONS.ExportMsh      = sProcess.options.exportmsh.Value;
    % Compute mesh
    [FemFile, errMsg] = Compute(iSubject, [], OPTIONS, 0);
    if isempty(FemFile)
        bst_report('Error', sProcess, [], errMsg);
        return;
    elseif ~isempty(errMsg)
        bst_report('Warning', sProcess, [], errMsg);
    end
    % Return the input file (the FEM mesh is an anatomy file)
    OutputFiles = {'import'};
end


%% ===== COMPUTE =====
% Mesh surfaces of a subject and save the FEM mesh in the database
% OUTPUTS: FemFile = relative path to the new FEM file ([] if an error occurred)
%          errMsg  = error message, or warnings if FemFile is not empty
function [FemFile, errMsg] = Compute(iSubject, SurfFiles, OPTIONS, isInteractive)
    FemFile = [];
    % Parse inputs
    if (nargin < 4) || isempty(isInteractive)
        isInteractive = 0;
    end
    if (nargin < 3) || isempty(OPTIONS)
        OPTIONS = GetDefaultOptions();
    else
        OPTIONS = struct_copy_fields(OPTIONS, GetDefaultOptions(), 0);
    end
    if (nargin < 2)
        SurfFiles = [];
    end
    % Load surfaces
    [Surfs, errMsg] = LoadSurfaces(iSubject, SurfFiles);
    if ~isempty(errMsg)
        return;
    end
    % Progress bar
    isProgress = bst_progress('isVisible');
    if ~isProgress
        bst_progress('start', 'Generate FEM mesh', 'Generating FEM mesh (gmsh)...');
    end
    bst_progress('text', 'Generating FEM mesh (gmsh)...');
    bst_progress('setpluginlogo', 'gmsh');
    % Generate mesh
    try
        [node, elem, TissueLabels, Q, MshFile] = MeshSurfaces(Surfs, OPTIONS);
    catch e
        errMsg = e.message;
        bst_progress('removeimage');
        if ~isProgress
            bst_progress('stop');
        end
        return;
    end
    errMsg = strjoin(Q.Warnings, char(10));
    % Output structure
    FemMat = db_template('femmat');
    FemMat.Comment      = sprintf('FEM %dV (gmsh, %d layers)', size(node,1), length(TissueLabels));
    FemMat.Vertices     = node;
    FemMat.Elements     = elem(:,1:4);
    FemMat.Tissue       = elem(:,5);
    FemMat.TissueLabels = TissueLabels;
    FemMat = bst_history('add', FemMat, 'process_fem_mesh_gmsh', GetHistoryOptions(OPTIONS, {Surfs.FileName}));
    % Save in the anatomy folder of the subject
    sSubject = bst_get('Subject', iSubject);
    FemFullFile = file_unique(bst_fullfile(bst_fileparts(file_fullpath(sSubject.FileName)), sprintf('tess_fem_gmsh_%dV.mat', size(node,1))));
    bst_save(FemFullFile, FemMat, 'v7');
    db_add_surface(iSubject, FemFullFile, FemMat.Comment);
    FemFile = file_short(FemFullFile);
    % Copy the .msh file next to the FEM file
    if OPTIONS.ExportMsh && ~isempty(MshFile)
        [FemDir, FemBase] = bst_fileparts(FemFullFile);
        file_copy(MshFile, bst_fullfile(FemDir, [FemBase '.msh']));
        file_delete(bst_fileparts(MshFile), 1, 1);
    end
    % Close progress bar
    bst_progress('removeimage');
    if ~isProgress
        bst_progress('stop');
    end
end


%% ===== LOAD SURFACES =====
% Load the surfaces of a subject, with their tissue labels, sorted from inner to outer
function [Surfs, errMsg] = LoadSurfaces(iSubject, SurfFiles)
    Surfs = [];
    errMsg = '';
    % Default surfaces of the subject
    if (nargin < 2) || isempty(SurfFiles)
        sSubject = bst_get('Subject', iSubject);
        if isempty(sSubject.iScalp) || isempty(sSubject.iOuterSkull) || isempty(sSubject.iInnerSkull)
            errMsg = ['Method "gmsh" requires three surfaces: head, inner skull and outer skull.' 10 ...
                      'Create them with process "Generate BEM surfaces" first.'];
            return;
        end
        SurfFiles = {sSubject.Surface(sSubject.iInnerSkull).FileName, ...
                     sSubject.Surface(sSubject.iOuterSkull).FileName, ...
                     sSubject.Surface(sSubject.iScalp).FileName};
    elseif ischar(SurfFiles)
        SurfFiles = {SurfFiles};
    end
    % Load surfaces and get tissue labels
    Surfs = repmat(struct('Vertices', [], 'Faces', [], 'Label', '', 'FileName', ''), 1, length(SurfFiles));
    vol = zeros(1, length(SurfFiles));
    for i = 1:length(SurfFiles)
        [sSubject, iSubj, iSurf] = bst_get('SurfaceFile', SurfFiles{i});
        if isempty(iSurf)
            errMsg = ['Surface not found in the database: ' SurfFiles{i}];
            return;
        end
        if ~strcmpi(sSubject.Surface(iSurf).SurfaceType, 'Other')
            Surfs(i).Label = process_fem_mesh('GetFemLabel', sSubject.Surface(iSurf).SurfaceType);
        else
            Surfs(i).Label = process_fem_mesh('GetFemLabel', sSubject.Surface(iSurf).Comment);
        end
        sSurf = in_tess_bst(SurfFiles{i});
        Surfs(i).Vertices = sSurf.Vertices;
        Surfs(i).Faces    = sSurf.Faces;
        Surfs(i).FileName = file_short(SurfFiles{i});
        vol(i) = abs(sum(dot(sSurf.Vertices(sSurf.Faces(:,1),:), cross(sSurf.Vertices(sSurf.Faces(:,2),:), sSurf.Vertices(sSurf.Faces(:,3),:), 2), 2)) / 6);
    end
    % Sort from inner to outer: by enclosed volume
    [vol, iSort] = sort(vol);
    Surfs = Surfs(iSort);
    % If there is a CSF layer but nothing inside: rename into BRAIN (same as iso2mesh methods)
    Labels = {Surfs.Label};
    if ismember('csf', Labels) && ~ismember('white', Labels) && ~ismember('gray', Labels)
        Surfs(strcmpi(Labels, 'csf')).Label = 'brain';
    end
end


%% ===== DEFAULT OPTIONS =====
function OPTIONS = GetDefaultOptions()
    OPTIONS = struct(...
        'GlobalSize',      3, ...              % Default element size (mm)
        'TissueSizes',     struct('white', 2, 'gray', 2, 'brain', 2, 'csf', 2, 'skull', 2.5, 'scalp', 3), ... % Element size per tissue label (mm)
        'Remesh',          1, ...              % Remesh the input surfaces with gmsh before the volume meshing
        'FeatureAngle',    40, ...             % Remesh: Angle (degrees) above which edges are preserved
        'RefineSurfFile',  '', ...             % Graded refinement: surface file (vertices used as refinement points)
        'RefineVertices',  [], ...             % Graded refinement: [N x 3] points in meters (used if RefineSurfFile is empty)
        'RefineMin',       1, ...              % Graded refinement: element size near the points (mm)
        'RefineMax',       [], ...             % Graded refinement: element size far from the points (mm), empty = GlobalSize
        'RefineDistMin',   2, ...              % Graded refinement: distance below which the size is RefineMin (mm)
        'RefineDistMax',   20, ...             % Graded refinement: distance above which the size is RefineMax (mm)
        'Algorithm',       'delaunay', ...     % 3D algorithm: {'delaunay', 'hxt', 'frontal'}
        'Optimize',        1, ...              % Optimize the tetrahedra with gmsh
        'OptimizeNetgen',  0, ...              % Optimize the tetrahedra with Netgen
        'OptimizePasses',  1, ...              % Number of optimization passes
        'Order',           1, ...              % Element order (2: second-order elements only in the exported .msh)
        'NumThreads',      feature('numcores'), ... % Number of threads
        'ExportMsh',       0, ...              % Keep a copy of the .msh file
        'KeepTmp',         0);                 % Keep the temporary folder (debugging)
end


%% ===== MESH SURFACES =====
function [node, elem, TissueLabels, Q, MshFile] = MeshSurfaces(Surfs, OPTIONS)
    % Options
    OPTIONS = struct_copy_fields(OPTIONS, GetDefaultOptions(), 0);
    nLayers = length(Surfs);
    TissueLabels = {Surfs.Label};
    LayerSizes = GetLayerSizes(TissueLabels, OPTIONS);
    % Check the input surfaces before calling gmsh
    [isOk, errMsg] = bst_gmsh('CheckSurfaces', Surfs);
    if ~isOk
        error(errMsg);
    end
    % Temporary folder
    TmpDir = bst_get('BrainstormTmpDir', 0, sprintf('gmsh%06d', randi(999999)));
    if ~isfolder(TmpDir)
        mkdir(TmpDir);
    end
    if ~OPTIONS.KeepTmp && ~OPTIONS.ExportMsh
        cleanTmp = onCleanup(@() file_delete(TmpDir, 1, 1));
    end

    % ===== WRITE SURFACES =====
    for i = 1:nLayers
        StlFile = bst_fullfile(TmpDir, sprintf('surf%d.stl', i));
        bst_gmsh('WriteStl', StlFile, Surfs(i).Vertices, Surfs(i).Faces);
        % Remesh the surface: interface between layers i and i+1 uses the smallest of the two sizes
        if OPTIONS.Remesh
            SurfSize = min(LayerSizes(i:min(i+1, nLayers)));
            [Vertices, Faces] = RemeshStl(StlFile, SurfSize, OPTIONS.FeatureAngle);
            bst_gmsh('WriteStl', StlFile, Vertices, Faces);
        end
    end

    % ===== REFINEMENT POINTS =====
    RefinePoints = OPTIONS.RefineVertices;
    if ~isempty(OPTIONS.RefineSurfFile)
        sRefine = in_tess_bst(OPTIONS.RefineSurfFile);
        RefinePoints = sRefine.Vertices;
    end
    % Limit the number of points in the distance field
    nMaxPoints = 5000;
    if (size(RefinePoints, 1) > nMaxPoints)
        RefinePoints = RefinePoints(round(linspace(1, size(RefinePoints,1), nMaxPoints)), :);
    end

    % ===== WRITE GEO SCRIPT =====
    MshFile = bst_fullfile(TmpDir, 'mesh.msh');
    GeoFile = bst_fullfile(TmpDir, 'mesh.geo');
    WriteMeshGeo(GeoFile, nLayers, LayerSizes, RefinePoints, OPTIONS);

    % ===== CALL GMSH =====
    try
        bst_gmsh('Run', GeoFile, '');
        [node, elem] = bst_gmsh('ReadMsh', MshFile);
    catch e
        error([e.message 10 10 GetThicknessReport(Surfs, LayerSizes)]);
    end

    % ===== POST-PROCESSING =====
    [node, elem] = bst_gmsh('RemoveUnusedNodes', node, elem);
    elem = bst_gmsh('FixOrientation', node, elem);
    % Every layer must contain elements
    for i = 1:nLayers
        if ~any(elem(:,5) == i)
            error(['Tissue "' TissueLabels{i} '": no elements generated.' 10 10 GetThicknessReport(Surfs, LayerSizes)]);
        end
    end
    % Quality statistics
    Q = bst_gmsh('MeshQuality', node, elem);
    % Warnings: layers thinner than half of their element size, degenerated elements
    Q.Warnings = {};
    Thickness = GetLayerThickness(Surfs);
    for i = 2:nLayers
        if (Thickness(i) < 0.5 * LayerSizes(i))
            Q.Warnings{end+1} = sprintf('Tissue "%s" is very thin (%.2f mm) compared with its element size (%g mm): elements may be flat.', TissueLabels{i}, Thickness(i), LayerSizes(i));
        end
    end
    for t = 1:length(Q.Tissue)
        if (Q.Tissue(t).MinGamma < 0.01)
            Q.Warnings{end+1} = sprintf('Tissue "%s" contains degenerated elements (minimum quality %.4f).', TissueLabels{Q.Tissue(t).Label}, Q.Tissue(t).MinGamma);
        end
    end
end


%% ===============================================================================================
%  ===== HELPER FUNCTIONS ========================================================================
%  ===============================================================================================

%% ===== FORMAT TISSUE SIZES =====
% Structure of sizes => 'brain=2, skull=2.5, scalp=3'
function str = FormatTissueSizes(TissueSizes)
    names = fieldnames(TissueSizes);
    str = strjoin(cellfun(@(n) sprintf('%s=%g', n, TissueSizes.(n)), names, 'UniformOutput', 0), ', ');
end


%% ===== PARSE TISSUE SIZES =====
% 'brain=2, skull=2.5, scalp=3' => structure of sizes
function [TissueSizes, errMsg] = ParseTissueSizes(str)
    TissueSizes = struct();
    errMsg = '';
    tok = regexp(str, '([A-Za-z]\w*)\s*=\s*([\d\.]+)', 'tokens');
    if isempty(tok) && ~isempty(strtrim(str))
        errMsg = ['Invalid element sizes per tissue: "' str '" (expected format: brain=2, skull=2.5, scalp=3).'];
        return;
    end
    for i = 1:length(tok)
        TissueSizes.(lower(tok{i}{1})) = str2double(tok{i}{2});
    end
end


%% ===== GET HISTORY OPTIONS =====
% Options as a flat structure that can be printed in the history of the file
function sHist = GetHistoryOptions(OPTIONS, SurfFiles)
    sHist = OPTIONS;
    sHist.TissueSizes = FormatTissueSizes(OPTIONS.TissueSizes);
    sHist.RefineVertices = size(OPTIONS.RefineVertices, 1);
    sHist.Surfaces = SurfFiles;
    sHist = rmfield(sHist, 'KeepTmp');
end


%% ===== GET LAYER SIZES =====
% Element size (mm) for each tissue label, from OPTIONS.TissueSizes or OPTIONS.GlobalSize
function LayerSizes = GetLayerSizes(TissueLabels, OPTIONS)
    LayerSizes = repmat(OPTIONS.GlobalSize, 1, length(TissueLabels));
    for i = 1:length(TissueLabels)
        if isvarname(TissueLabels{i}) && isfield(OPTIONS.TissueSizes, TissueLabels{i}) && ~isempty(OPTIONS.TissueSizes.(TissueLabels{i}))
            LayerSizes(i) = OPTIONS.TissueSizes.(TissueLabels{i});
        end
    end
end


%% ===== REMESH STL =====
% Remesh a closed STL surface with gmsh at a given element size (mm), preserving sharp features
function [Vertices, Faces] = RemeshStl(StlFile, SizeMm, FeatureAngle)
    [StlDir, StlBase] = bst_fileparts(StlFile);
    GeoFile = bst_fullfile(StlDir, [StlBase '_remesh.geo']);
    MshFile = bst_fullfile(StlDir, [StlBase '_remesh.msh']);
    WriteText(GeoFile, {...
        'Mesh.MshFileVersion = 4.1;', ...
        sprintf('Merge "%s.stl";', StlBase), ...
        sprintf('ClassifySurfaces{%g*Pi/180, 1, 1, Pi};', FeatureAngle), ...
        'CreateGeometry;', ...
        sprintf('Mesh.MeshSizeMin = %g;', 0.8 * SizeMm), ...
        sprintf('Mesh.MeshSizeMax = %g;', SizeMm), ...
        'Mesh.MeshSizeFromCurvature = 0;', ...
        'Mesh 2;', ...
        sprintf('Save "%s_remesh.msh";', StlBase)});
    bst_gmsh('Run', GeoFile, '');
    [node, elem, tri] = bst_gmsh('ReadMsh', MshFile);
    % Keep only the nodes used by the triangles
    iUsed = unique(tri(:,1:3));
    newIndex = zeros(size(node,1), 1);
    newIndex(iUsed) = 1:length(iUsed);
    Vertices = node(iUsed, :);
    Faces = newIndex(tri(:,1:3));
end


%% ===== WRITE MESH GEO =====
function WriteMeshGeo(GeoFile, nLayers, LayerSizes, RefinePoints, OPTIONS)
    switch lower(OPTIONS.Algorithm)
        case 'delaunay',  alg3d = 1;
        case 'frontal',   alg3d = 4;
        case 'hxt',       alg3d = 10;
        otherwise,        error(['Unknown 3D algorithm: ' OPTIONS.Algorithm]);
    end
    geo = {'Mesh.MshFileVersion = 4.1;', 'Mesh.SaveAll = 0;', 'Geometry.Tolerance = 1e-6;', ...
           sprintf('General.NumThreads = %d;', OPTIONS.NumThreads)};
    % Surfaces and volumes: volume i is the shell between surfaces i-1 and i
    for i = 1:nLayers
        geo{end+1} = sprintf('Merge "surf%d.stl";', i);
    end
    for i = 1:nLayers
        geo{end+1} = sprintf('Surface Loop(%d) = {%d};', i, i);
        if (i == 1)
            geo{end+1} = 'Volume(1) = {1};';
        else
            geo{end+1} = sprintf('Volume(%d) = {%d, %d};', i, i, i-1);
        end
        geo{end+1} = sprintf('Physical Volume(%d) = {%d};', i, i);
    end
    % Element size in each volume
    for i = 1:nLayers
        geo{end+1} = sprintf('Field[%d] = Constant; Field[%d].VolumesList = {%d}; Field[%d].VIn = %g; Field[%d].VOut = 1e22;', i, i, i, i, LayerSizes(i), i);
    end
    iFields = 1:nLayers;
    % Graded refinement around points
    if ~isempty(RefinePoints)
        RefineMax = OPTIONS.RefineMax;
        if isempty(RefineMax)
            RefineMax = OPTIONS.GlobalSize;
        end
        iPt0 = 100000;
        for k = 1:size(RefinePoints, 1)
            geo{end+1} = sprintf('Point(%d) = {%.6f, %.6f, %.6f};', iPt0 + k, RefinePoints(k,:) .* 1000);
        end
        iDist = nLayers + 1;
        geo{end+1} = sprintf('Field[%d] = Distance; Field[%d].PointsList = {%d:%d};', iDist, iDist, iPt0 + 1, iPt0 + size(RefinePoints,1));
        geo{end+1} = sprintf('Field[%d] = Threshold; Field[%d].InField = %d; Field[%d].SizeMin = %g; Field[%d].SizeMax = %g; Field[%d].DistMin = %g; Field[%d].DistMax = %g;', ...
                             iDist + 1, iDist + 1, iDist, iDist + 1, OPTIONS.RefineMin, iDist + 1, RefineMax, iDist + 1, OPTIONS.RefineDistMin, iDist + 1, OPTIONS.RefineDistMax);
        iFields = [iFields, iDist + 1];
    end
    iMin = max(iFields) + 1;
    geo{end+1} = sprintf('Field[%d] = Min; Field[%d].FieldsList = {%s}; Background Field = %d;', iMin, iMin, strjoin(arrayfun(@num2str, iFields, 'UniformOutput', 0), ', '), iMin);
    geo{end+1} = 'Mesh.MeshSizeExtendFromBoundary = 0; Mesh.MeshSizeFromPoints = 0; Mesh.MeshSizeFromCurvature = 0;';
    % Algorithm, optimization, order
    geo{end+1} = sprintf('Mesh.Algorithm3D = %d;', alg3d);
    geo{end+1} = sprintf('Mesh.Optimize = %d; Mesh.OptimizeNetgen = %d; Mesh.OptimizeThreshold = 0.3;', OPTIONS.Optimize > 0, OPTIONS.OptimizeNetgen > 0);
    geo{end+1} = 'Mesh 3;';
    for k = 2:OPTIONS.OptimizePasses
        if OPTIONS.Optimize
            geo{end+1} = 'OptimizeMesh "";';
        end
        if OPTIONS.OptimizeNetgen
            geo{end+1} = 'OptimizeMesh "Netgen";';
        end
    end
    if (OPTIONS.Order == 2)
        geo{end+1} = 'SetOrder 2;';
    end
    geo{end+1} = 'Save "mesh.msh";';
    WriteText(GeoFile, geo);
end


%% ===== LAYER THICKNESS =====
% Minimum distance (mm) between the vertices of each surface and the previous one (first layer: Inf)
function Thickness = GetLayerThickness(Surfs)
    Thickness = Inf(1, length(Surfs));
    for i = 2:length(Surfs)
        [tmp, dist] = bst_nearest(Surfs(i).Vertices, Surfs(i-1).Vertices, 1, 0);
        Thickness(i) = min(dist) * 1000;
    end
end


%% ===== THICKNESS REPORT =====
% Minimum layer thickness compared with the element size of each layer
function strReport = GetThicknessReport(Surfs, LayerSizes)
    Thickness = GetLayerThickness(Surfs);
    strReport = 'Minimum layer thickness (approximated from the surface vertices):';
    for i = 2:length(Surfs)
        strReport = [strReport, 10, sprintf('   - Layer "%s": %.2f mm (element size: %g mm)', Surfs(i).Label, Thickness(i), LayerSizes(i))];
    end
    strReport = [strReport, 10, 'Layers thinner than the element size may fail: reduce the size of this tissue, or fix the surfaces.'];
end


%% ===== WRITE TEXT FILE =====
function WriteText(FileName, Lines)
    fid = fopen(FileName, 'w');
    if (fid < 0)
        error(['Cannot open file for writing: ' FileName]);
    end
    fprintf(fid, '%s\n', Lines{:});
    fclose(fid);
end
