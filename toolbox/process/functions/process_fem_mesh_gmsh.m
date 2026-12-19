function varargout = process_fem_mesh_gmsh( varargin )
% PROCESS_FEM_MESH_GMSH: Generate a tetrahedral FEM mesh from nested surfaces with gmsh.
%
% USAGE:                         OutputFiles = process_fem_mesh_gmsh('Run', sProcess, sInputs)
%                                     OPTIONS = process_fem_mesh_gmsh('GetDefaultOptions')
%                           [FemFile, errMsg] = process_fem_mesh_gmsh('Compute', iSubject, SurfFiles=[default], OPTIONS=[], isInteractive=0)
%                             [Surfs, errMsg] = process_fem_mesh_gmsh('LoadSurfaces', iSubject, SurfFiles=[default])
%                                     NewFile = process_fem_mesh_gmsh('RemeshSurface', SurfFile, SizeMm=[ask], FeatureAngle=40)
%                                      NewFem = process_fem_mesh_gmsh('RefineFem', FemFile, OPTIONS=[ask])
%        [node, elem, TissueLabels, Q, MshFile] = process_fem_mesh_gmsh('MeshSurfaces', Surfs, OPTIONS)
%                                                process_fem_mesh_gmsh('ComputeInteractive', iSubject, SurfFiles=[default])
%                                  LayerSizes = process_fem_mesh_gmsh('GetLayerSizes', TissueLabels, OPTIONS)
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
%    - MshFile      : Path to the output .msh file (only kept if OPTIONS.ExportMsh or OPTIONS.KeepTmp;
%                     with ExportMsh, the file is outside of the temporary folder and must be deleted by the caller)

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
    sProcess.Index       = 26;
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
                                     'To mesh other surfaces: process_fem_mesh_gmsh(''Compute'', iSubject, SurfFiles).<BR><BR>'];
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
    % Read-only database
    if bst_get('ReadOnly')
        errMsg = 'Generate FEM mesh (gmsh): the database is read-only.';
        return;
    end
    % Load surfaces
    [Surfs, errMsg] = LoadSurfaces(iSubject, SurfFiles);
    if ~isempty(errMsg)
        return;
    end
    % Subject using the default anatomy: the mesh is saved in the default anatomy (subject #0)
    sSubject = bst_get('Subject', iSubject);
    if sSubject.UseDefaultAnat
        iSubject = 0;
    end
    % Labels edited by the user
    if ~isempty(OPTIONS.TissueLabels)
        if (length(OPTIONS.TissueLabels) ~= length(Surfs))
            errMsg = 'The number of tissue labels does not match the number of surfaces.';
            return;
        end
        [Surfs.Label] = deal(OPTIONS.TissueLabels{:});
    end
    errMsg = CheckLabels({Surfs.Label});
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
    cleanProgress = onCleanup(@() CloseProgress(isProgress));
    % Generate mesh
    try
        [node, elem, TissueLabels, Q, MshFile] = MeshSurfaces(Surfs, OPTIONS);
    catch e
        errMsg = e.message;
        return;
    end
    % Exported .msh file: deleted when the function exits, also after an error
    if ~isempty(MshFile) && OPTIONS.ExportMsh && ~OPTIONS.KeepTmp
        cleanMsh = onCleanup(@() DeleteMsh(MshFile));
    end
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
    if OPTIONS.ExportMsh
        Q.Warnings{end+1} = SaveMsh(MshFile, FemFullFile);
    end
    % Return the warnings
    errMsg = strjoin(Q.Warnings(~cellfun(@isempty, Q.Warnings)), char(10));
end


%% ===== COMPUTE: INTERACTIVE =====
% Ask the options in the interactive window, generate the mesh and display it
function ComputeInteractive(iSubject, SurfFiles) %#ok<DEFNU>
    if (nargin < 2)
        SurfFiles = [];
    end
    % Load surfaces
    [Surfs, errMsg] = LoadSurfaces(iSubject, SurfFiles);
    if ~isempty(errMsg)
        bst_error(errMsg, 'Generate FEM mesh (gmsh)', 0);
        return;
    end
    % Ask options
    sInput.Surfs    = Surfs;
    sInput.iSubject = iSubject;
    sInput.OPTIONS  = GetDefaultOptions();
    OPTIONS = gui_show_dialog('Generate FEM mesh (gmsh)', @panel_femgmsh, 1, [], sInput);
    if isempty(OPTIONS)
        return;
    end
    % Generate mesh
    bst_progress('start', 'Generate FEM mesh', 'Generating FEM mesh (gmsh)...');
    cleanProgress = onCleanup(@() CloseProgress(0));
    [FemFile, errMsg] = Compute(iSubject, {Surfs.FileName}, OPTIONS, 1);
    clear cleanProgress;
    if isempty(FemFile)
        bst_error(errMsg, 'Generate FEM mesh (gmsh)', 0);
        return;
    elseif ~isempty(errMsg)
        java_dialog('warning', errMsg, 'Generate FEM mesh (gmsh)');
    end
    % Display the mesh and its quality
    view_surface_fem(FemFile, [], [], [], 'NewFigure');
    FemMat = load(file_fullpath(FemFile), 'Vertices', 'Elements', 'Tissue', 'TissueLabels');
    Q = bst_gmsh('MeshQuality', FemMat.Vertices, [FemMat.Elements, FemMat.Tissue]);
    bst_gmsh('ShowQuality', Q, FemMat.TissueLabels);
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
    % Subject that contains the anatomy of the target subject (default anatomy: subject #0)
    sTargetSubject = bst_get('Subject', iSubject);
    if (iSubject > 0) && sTargetSubject.UseDefaultAnat
        iAnatSubject = 0;
    else
        iAnatSubject = iSubject;
    end
    % Load surfaces and get tissue labels
    Surfs = repmat(struct('Vertices', [], 'Faces', [], 'Label', '', 'FileName', ''), 1, length(SurfFiles));
    vol = zeros(1, length(SurfFiles));
    for i = 1:length(SurfFiles)
        [sSubject, iSubj, iSurf] = bst_get('SurfaceFile', SurfFiles{i});
        if isempty(iSurf)
            errMsg = ['Surface not found in the database: ' SurfFiles{i}];
            return;
        elseif (iSubj ~= iAnatSubject)
            errMsg = ['All the surfaces must belong to the same subject as the FEM mesh ("' sTargetSubject.Name '"): ' SurfFiles{i}];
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
    % If the innermost layer is CSF and there is no gray or white matter: rename into BRAIN (as the iso2mesh methods)
    Labels = {Surfs.Label};
    if ~isempty(Surfs) && strcmpi(Surfs(1).Label, 'csf') && ~ismember('white', Labels) && ~ismember('gray', Labels)
        Surfs(1).Label = 'brain';
    end
end


%% ===== REMESH SURFACE =====
% Remesh one surface of the database with gmsh, save it as a new surface of the same type
function NewFile = RemeshSurface(SurfFile, SizeMm, FeatureAngle)
    NewFile = [];
    if bst_get('ReadOnly')
        error('Remesh with gmsh: the database is read-only.');
    end
    % Ask options
    if (nargin < 2) || isempty(SizeMm)
        res = java_dialog('input', {'Element size (mm):', 'Preserve edges sharper than (degrees):'}, 'Remesh with gmsh', [], {'3', '40'});
        if isempty(res)
            return;
        end
        SizeMm = str2double(res{1});
        FeatureAngle = str2double(res{2});
        if isnan(SizeMm) || (SizeMm <= 0) || isnan(FeatureAngle)
            bst_error('Invalid values.', 'Remesh with gmsh', 0);
            return;
        end
    elseif (nargin < 3) || isempty(FeatureAngle)
        FeatureAngle = 40;
    end
    % Get surface in the database
    [sSubject, iSubject, iSurface] = bst_get('SurfaceFile', SurfFile);
    if isempty(iSurface)
        error(['Surface not found in the database: ' SurfFile]);
    end
    isProgress = bst_progress('isVisible');
    if ~isProgress
        bst_progress('start', 'Remesh with gmsh', 'Remeshing surface (gmsh)...');
    end
    bst_progress('setpluginlogo', 'gmsh');
    cleanProgress = onCleanup(@() CloseProgress(isProgress));
    % Remesh in a temporary folder
    sSurf = in_tess_bst(SurfFile);
    TmpDir = NewTmpDir();
    cleanTmp = onCleanup(@() file_delete(TmpDir, 1, 1));
    StlFile = bst_fullfile(TmpDir, 'surf.stl');
    bst_gmsh('WriteStl', StlFile, sSurf.Vertices, sSurf.Faces);
    [Vertices, Faces, strWarning] = RemeshStl(StlFile, SizeMm, FeatureAngle);
    if ~isempty(strWarning)
        disp(['BST> gmsh: ' strrep(strWarning, '"surf"', ['"' sSurf.Comment '"'])]);
    end
    % New surface structure
    sNew = db_template('surfacemat');
    sNew.Vertices = Vertices;
    sNew.Faces    = Faces;
    % Same comment as tess_remesh (the tissue of a surface of type Other is detected from its comment: no "gmsh")
    sNew.Comment  = sprintf('%s_remesh%dV', sSurf.Comment, size(Vertices,1));
    sNew = bst_history('add', sNew, 'remesh', sprintf('gmsh: size=%g mm, feature angle=%g degrees, from %s', SizeMm, FeatureAngle, file_short(SurfFile)));
    % Cortex: the new surface has no registration and no atlas, it must not replace the default cortex
    % (no "cortex" in the file name: the type is detected from the file name when the subject is reloaded)
    [fPath, fBase] = bst_fileparts(file_fullpath(SurfFile));
    SurfaceType = sSubject.Surface(iSurface).SurfaceType;
    if strcmpi(SurfaceType, 'Cortex')
        SurfaceType = 'Other';
        fBase = 'tess';
    end
    % Save and register in the database
    NewFullFile = file_unique(bst_fullfile(fPath, sprintf('%s_gmsh%dV.mat', fBase, size(Vertices,1))));
    bst_save(NewFullFile, sNew, 'v7');
    db_add_surface(iSubject, NewFullFile, sNew.Comment, SurfaceType);
    NewFile = file_short(NewFullFile);
end


%% ===== REFINE FEM MESH =====
% Re-mesh an existing FEM mesh (nested-shell meshes only) with smaller elements
function NewFem = RefineFem(FemFile, OPTIONS)
    NewFem = [];
    isInteractive = (nargin < 2) || isempty(OPTIONS);
    if bst_get('ReadOnly')
        error('Refine with gmsh: the database is read-only.');
    end
    % Get FEM file in the database
    [sSubject, iSubject, iSurface] = bst_get('SurfaceFile', FemFile);
    if isempty(iSurface)
        error(['FEM mesh not found in the database: ' FemFile]);
    end
    FemMat = load(file_fullpath(FemFile));
    if (size(FemMat.Elements, 2) ~= 4)
        error('Refine with gmsh supports tetrahedral meshes only.');
    end
    % Ask options: factor applied to the current element size of each tissue
    if isInteractive
        res = java_dialog('input', 'Factor applied to the current element size of each tissue (0.5 = elements twice smaller):', 'Refine with gmsh', [], '0.5');
        if isempty(res)
            return;
        end
        factor = str2double(res);
        if isnan(factor) || (factor <= 0)
            bst_error('Invalid factor.', 'Refine with gmsh', 0);
            return;
        end
        OPTIONS = struct('RefineFactor', factor);
    end
    OPTIONS = struct_copy_fields(OPTIONS, GetDefaultOptions(), 0);
    % Order the tissues from inner to outer: maximum distance of their nodes to the center of the mesh
    nTissue = length(FemMat.TissueLabels);
    Center = mean(FemMat.Vertices, 1);
    rMax = zeros(1, nTissue);
    for t = 1:nTissue
        iNodes = unique(FemMat.Elements(FemMat.Tissue == t, :));
        if ~isempty(iNodes)
            rMax(t) = max(sqrt(sum(bsxfun(@minus, FemMat.Vertices(iNodes,:), Center).^2, 2)));
        end
    end
    [tmp, iOrder] = sort(rMax);
    % Outer boundary of each tissue (union of the tissue and all the tissues inside it)
    Surfs = repmat(struct('Vertices', [], 'Faces', [], 'Label', ''), 1, nTissue);
    for k = 1:nTissue
        [Surfs(k).Vertices, Surfs(k).Faces] = GetBoundarySurface(FemMat.Vertices, FemMat.Elements(ismember(FemMat.Tissue, iOrder(1:k)), :));
        Surfs(k).Label = FemMat.TissueLabels{iOrder(k)};
    end
    % Element sizes: factor applied to the current mean edge length of each tissue
    % (the mean edge length of the gmsh meshes is about 1.3 times the requested size)
    if ~isempty(OPTIONS.RefineFactor)
        Q = bst_gmsh('MeshQuality', FemMat.Vertices, [FemMat.Elements, FemMat.Tissue]);
        MeanEdge = zeros(1, nTissue) + mean([Q.Tissue.MeanEdge]);
        MeanEdge([Q.Tissue.Label]) = [Q.Tissue.MeanEdge];
        OPTIONS.LayerSizes = MeanEdge(iOrder) .* 1000 .* OPTIONS.RefineFactor ./ 1.3;
    end
    [isOk, errMsg] = bst_gmsh('CheckSurfaces', Surfs);
    if ~isOk
        error(['Refine with gmsh supports nested-shell meshes only (tissues must be strictly nested).' 10 errMsg]);
    end
    % Conductivity tensors are lost
    if isfield(FemMat, 'Tensors') && ~isempty(FemMat.Tensors)
        strWarning = 'The conductivity tensors of the input mesh are not copied to the refined mesh: compute them again.';
        disp(['BST> Warning: ' strWarning]);
        if isInteractive
            java_dialog('warning', strWarning, 'Refine with gmsh');
        end
    end
    % Generate mesh
    isProgress = bst_progress('isVisible');
    if ~isProgress
        bst_progress('start', 'Refine with gmsh', 'Refining FEM mesh (gmsh)...');
    end
    bst_progress('setpluginlogo', 'gmsh');
    cleanProgress = onCleanup(@() CloseProgress(isProgress));
    [node, elem, TissueLabels, Q, MshFile] = MeshSurfaces(Surfs, OPTIONS);
    if ~isempty(MshFile) && OPTIONS.ExportMsh && ~OPTIONS.KeepTmp
        cleanMsh = onCleanup(@() DeleteMsh(MshFile));
    end
    % Save new FEM file
    NewMat = db_template('femmat');
    NewMat.Comment      = sprintf('%s | refined gmsh', FemMat.Comment);
    NewMat.Vertices     = node;
    NewMat.Elements     = elem(:,1:4);
    NewMat.Tissue       = elem(:,5);
    NewMat.TissueLabels = TissueLabels;
    NewMat = bst_history('add', NewMat, 'process_fem_mesh_gmsh', GetHistoryOptions(OPTIONS, {file_short(FemFile)}));
    NewFullFile = file_unique(bst_fullfile(bst_fileparts(file_fullpath(FemFile)), sprintf('tess_fem_gmsh_%dV.mat', size(node,1))));
    bst_save(NewFullFile, NewMat, 'v7');
    db_add_surface(iSubject, NewFullFile, NewMat.Comment);
    NewFem = file_short(NewFullFile);
    if OPTIONS.ExportMsh
        Q.Warnings{end+1} = SaveMsh(MshFile, NewFullFile);
    end
    % Display the warnings
    strWarning = strjoin(Q.Warnings(~cellfun(@isempty, Q.Warnings)), char(10));
    if ~isempty(strWarning)
        disp(['BST> Warning: ' strrep(strWarning, char(10), [10 'BST> Warning: '])]);
        if isInteractive
            bst_progress('stop');
            java_dialog('warning', strWarning, 'Refine with gmsh');
        end
    end
end


%% ===== DEFAULT OPTIONS =====
function OPTIONS = GetDefaultOptions()
    OPTIONS = struct(...
        'GlobalSize',      3.5, ...            % Default element size (mm)
        'TissueSizes',     struct('white', 3, 'gray', 3, 'brain', 3.5, 'csf', 2.5, 'skull', 2.5, 'scalp', 3.5), ... % Element size per tissue label (mm)
        'Remesh',          1, ...              % Remesh the input surfaces with gmsh before the volume meshing
        'FeatureAngle',    40, ...             % Remesh: Angle (degrees) above which edges are preserved
        'RefineSurfFile',  '', ...             % Graded refinement: surface file (vertices used as refinement points)
        'RefineVertices',  [], ...             % Graded refinement: [N x 3] points in meters (used if RefineSurfFile is empty)
        'RefineMin',       1, ...              % Graded refinement: element size near the points (mm)
        'RefineMax',       [], ...             % Graded refinement: element size at RefineDistMax (mm), empty = largest tissue size
        'RefineDistMin',   2, ...              % Graded refinement: distance below which the size is RefineMin (mm)
        'RefineDistMax',   20, ...             % Graded refinement: distance above which the tissue sizes are not changed (mm)
        'Algorithm',       'hxt', ...          % 3D algorithm: {'hxt', 'delaunay', 'frontal'} (HXT: fastest, fewest flat elements on real heads)
        'Optimize',        1, ...              % Optimize the tetrahedra with gmsh
        'OptimizeNetgen',  0, ...              % Optimize the tetrahedra with Netgen
        'OptimizePasses',  1, ...              % Number of optimization passes
        'Order',           1, ...              % Element order (2: second-order elements only in the exported .msh)
        'NumThreads',      feature('numcores'), ... % Number of threads
        'TissueLabels',    {{}}, ...           % Compute: Labels replacing the default tissue labels (sorted inner to outer)
        'LayerSizes',      [], ...             % Element size of each layer (mm), replaces TissueSizes if not empty
        'RefineFactor',    [], ...             % RefineFem: factor applied to the current mean edge length of each tissue
        'ExportMsh',       0, ...              % Keep a copy of the .msh file
        'KeepTmp',         0);                 % Keep the temporary folder (debugging)
end


%% ===== MESH SURFACES =====
function [node, elem, TissueLabels, Q, MshFile] = MeshSurfaces(Surfs, OPTIONS)
    % Options
    OPTIONS = struct_copy_fields(OPTIONS, GetDefaultOptions(), 0);
    nLayers = length(Surfs);
    TissueLabels = {Surfs.Label};
    errMsg = CheckLabels(TissueLabels);
    if ~isempty(errMsg)
        error(errMsg);
    end
    LayerSizes = GetLayerSizes(TissueLabels, OPTIONS);
    [OPTIONS, errMsg] = CheckRefineOptions(OPTIONS, LayerSizes);
    if ~isempty(errMsg)
        error(errMsg);
    end
    % Check the input surfaces before calling gmsh (written for gmsh as checked: vertices closer than 1 micrometer merged)
    [isOk, errMsg, Surfs] = bst_gmsh('CheckSurfaces', Surfs);
    if ~isOk
        error(errMsg);
    end
    % Temporary folder
    TmpDir = NewTmpDir();
    % Deleted when the function exits, also after an error
    if ~OPTIONS.KeepTmp
        cleanTmp = onCleanup(@() file_delete(TmpDir, 1, 1));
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

    % ===== WRITE SURFACES =====
    RemeshWarnings = {};
    RemeshSurfs = Surfs;
    StlFiles = cell(1, nLayers);
    for i = 1:nLayers
        StlFiles{i} = bst_fullfile(TmpDir, sprintf('surf%d.stl', i));
        bst_gmsh('WriteStl', StlFiles{i}, Surfs(i).Vertices, Surfs(i).Faces);
        % Remesh the surface: interface between layers i and i+1 uses the smallest of the two sizes
        if OPTIONS.Remesh
            SurfSize = min(LayerSizes(i:min(i+1, nLayers)));
            try
                [RemeshSurfs(i).Vertices, RemeshSurfs(i).Faces, strWarning] = RemeshStl(StlFiles{i}, SurfSize, OPTIONS.FeatureAngle, RefinePoints, OPTIONS);
            catch e
                strWarning = sprintf('Surface "%s" could not be remeshed with gmsh, the original surface was used: %s', Surfs(i).Label, strtok(e.message, char(10)));
            end
            if ~isempty(strWarning)
                RemeshWarnings{end+1} = strrep(strWarning, sprintf('"surf%d"', i), ['"' Surfs(i).Label '"']);
            end
        end
    end
    % Surfaces remeshed independently can intersect where the layers are thin: use the original surfaces
    if OPTIONS.Remesh
        [isOk, errMsg, RemeshSurfs] = bst_gmsh('CheckSurfaces', RemeshSurfs);
        if isOk
            for i = 1:nLayers
                bst_gmsh('WriteStl', StlFiles{i}, RemeshSurfs(i).Vertices, RemeshSurfs(i).Faces);
            end
        else
            RemeshWarnings{end+1} = ['The remeshed surfaces intersect, the original surfaces were used: ' errMsg];
        end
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
    Q.Warnings = RemeshWarnings;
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
    % Exported .msh file: moved out of the temporary folder before it is deleted
    if OPTIONS.ExportMsh && ~OPTIONS.KeepTmp
        [TmpParent, TmpName] = bst_fileparts(TmpDir, 1);
        ExportFile = bst_fullfile(TmpParent, [TmpName '.msh']);
        try
            isMoved = file_move(MshFile, ExportFile);
        catch
            isMoved = 0;
        end
        if isMoved
            MshFile = ExportFile;
        else
            MshFile = '';
        end
    end
end


%% ===== SAVE MSH =====
% Copy the exported .msh file next to the FEM file
function errMsg = SaveMsh(MshFile, FemFullFile)
    errMsg = '';
    [FemDir, FemBase] = bst_fileparts(FemFullFile);
    DestFile = bst_fullfile(FemDir, [FemBase '.msh']);
    try
        isCopied = ~isempty(MshFile) && file_copy(MshFile, DestFile);
    catch
        isCopied = 0;
    end
    if ~isCopied
        errMsg = ['The .msh file could not be saved: ' DestFile];
    end
end

%% ===== DELETE MSH =====
function DeleteMsh(MshFile)
    if ~isempty(MshFile) && file_exist(MshFile)
        file_delete(MshFile, 1);
    end
end

%% ===== CLOSE PROGRESS BAR =====
% Remove the plugin logo, and close the progress bar if it was not already open
function CloseProgress(isProgress)
    bst_progress('removeimage');
    if ~isProgress
        bst_progress('stop');
    end
end


%% ===============================================================================================
%  ===== HELPER FUNCTIONS ========================================================================
%  ===============================================================================================

%% ===== FORMAT TISSUE SIZES =====
% Structure of sizes => 'brain=2, skull=2.5, scalp=3'
function str = FormatTissueSizes(TissueSizes)
    items = [fieldnames(TissueSizes), struct2cell(TissueSizes)]';
    str = sprintf('%s=%g, ', items{:});
    str = str(1:end-2);
end


%% ===== PARSE TISSUE SIZES =====
% 'brain=2, skull=2.5, scalp=3' => structure of sizes
% Format: "label=size, label=size, ..." with sizes in mm, between 0.1 and 50
function [TissueSizes, errMsg] = ParseTissueSizes(str)
    TissueSizes = struct();
    errMsg = '';
    if isempty(strtrim(str))
        return;
    end
    strFormat = ' (expected format: brain=3.5, skull=2.5, scalp=3.5; sizes in mm between 0.1 and 50).';
    items = regexp(str, ',', 'split');
    for i = 1:length(items)
        tok = regexp(items{i}, '^\s*([A-Za-z]\w*)\s*=\s*(\S+)\s*$', 'tokens', 'once');
        if isempty(tok)
            errMsg = ['Invalid element size per tissue: "' strtrim(items{i}) '"' strFormat];
            return;
        end
        Label = lower(tok{1});
        Size = str2double(tok{2});
        if isnan(Size) || (Size < 0.1) || (Size > 50)
            errMsg = ['Invalid element size for tissue "' Label '": "' tok{2} '"' strFormat];
            return;
        elseif isfield(TissueSizes, Label)
            errMsg = ['Element size defined twice for tissue "' Label '".'];
            return;
        end
        TissueSizes.(Label) = Size;
    end
end


%% ===== GET HISTORY OPTIONS =====
% Options as a flat structure that can be printed in the history of the file
function sHist = GetHistoryOptions(OPTIONS, SurfFiles)
    sHist = OPTIONS;
    sHist.TissueSizes = FormatTissueSizes(OPTIONS.TissueSizes);
    sHist.RefineVertices = size(OPTIONS.RefineVertices, 1);
    sHist.LayerSizes = num2str(OPTIONS.LayerSizes, '%g ');
    sHist.Surfaces = SurfFiles;
    sHist = rmfield(sHist, 'KeepTmp');
end


%% ===== CHECK LABELS =====
% Tissue labels must be non-empty and unique (case and spaces ignored): used by fem_mergelayers and DUNEuro
function errMsg = CheckLabels(TissueLabels)
    errMsg = '';
    Labels = lower(strtrim(TissueLabels));
    for i = 1:length(Labels)
        if isempty(Labels{i})
            errMsg = sprintf('Tissue label of surface #%d is empty.', i);
            return;
        end
        iSame = find(strcmp(Labels, Labels{i}));
        if (length(iSame) > 1)
            errMsg = sprintf('Tissue labels must be unique: "%s" is used for surfaces #%s. Rename one of them.', Labels{i}, num2str(iSame, '%d '));
            return;
        end
    end
end


%% ===== GET LAYER SIZES =====
% Element size (mm) for each tissue label, from OPTIONS.TissueSizes or OPTIONS.GlobalSize
function LayerSizes = GetLayerSizes(TissueLabels, OPTIONS)
    % Sizes defined explicitly for each layer
    if isfield(OPTIONS, 'LayerSizes') && (length(OPTIONS.LayerSizes) == length(TissueLabels))
        LayerSizes = OPTIONS.LayerSizes(:)';
        return;
    end
    % Sizes defined by tissue label
    LayerSizes = repmat(OPTIONS.GlobalSize, 1, length(TissueLabels));
    for i = 1:length(TissueLabels)
        if isvarname(TissueLabels{i}) && isfield(OPTIONS.TissueSizes, TissueLabels{i}) && ~isempty(OPTIONS.TissueSizes.(TissueLabels{i}))
            LayerSizes(i) = OPTIONS.TissueSizes.(TissueLabels{i});
        end
    end
end


%% ===== CHECK REFINE OPTIONS =====
% Graded refinement: check the sizes and distances, set the default maximum size
function [OPTIONS, errMsg] = CheckRefineOptions(OPTIONS, LayerSizes)
    errMsg = '';
    if isempty(OPTIONS.RefineVertices) && isempty(OPTIONS.RefineSurfFile)
        return;
    end
    if isempty(OPTIONS.RefineMax)
        OPTIONS.RefineMax = max(LayerSizes);
    end
    allValues = {OPTIONS.RefineMin, OPTIONS.RefineMax, OPTIONS.RefineDistMin, OPTIONS.RefineDistMax};
    isValid = cellfun(@(c) isnumeric(c) && isreal(c) && (numel(c) == 1) && all(isfinite(c)), allValues);
    if ~all(isValid) || (OPTIONS.RefineMin <= 0) || (OPTIONS.RefineDistMin < 0)
        errMsg = 'Graded refinement: the sizes and distances must be positive values.';
    elseif (OPTIONS.RefineMin > OPTIONS.RefineMax)
        errMsg = sprintf('Graded refinement: the size near the surface (%g mm) must be smaller than the size far from it (%g mm).', OPTIONS.RefineMin, OPTIONS.RefineMax);
    elseif (OPTIONS.RefineDistMax <= OPTIONS.RefineDistMin)
        errMsg = 'Graded refinement: the maximum distance must be larger than the minimum distance.';
    end
end


%% ===== REMESH STL =====
% Remesh a closed STL surface with gmsh at a given element size (mm), preserving sharp features
% If gmsh cannot parametrize the patches delimited by the sharp edges (frequent on smooth BEM surfaces),
% the surface is remeshed again without preserving the sharp edges, and strWarning explains it.
% Optional: graded refinement around RefinePoints, with the same parameters as in the volume (OPTIONS.Refine*)
function [Vertices, Faces, strWarning] = RemeshStl(StlFile, SizeMm, FeatureAngle, RefinePoints, OPTIONS)
    strWarning = '';
    % Element size: uniform, or smaller around the refinement points
    if (nargin < 5) || isempty(RefinePoints)
        SizeMin = 0.8 * SizeMm;
        geoRefine = {};
    else
        SizeMin = min(0.8 * SizeMm, OPTIONS.RefineMin);
        geoRefine = [GetRefineField(1, RefinePoints, OPTIONS), ...
                     {'Background Field = 2;', 'Mesh.MeshSizeExtendFromBoundary = 0; Mesh.MeshSizeFromPoints = 0;'}];
    end
    [StlDir, StlBase] = bst_fileparts(StlFile);
    GeoFile = bst_fullfile(StlDir, [StlBase '_remesh.geo']);
    MshFile = bst_fullfile(StlDir, [StlBase '_remesh.msh']);
    AngleList = unique([FeatureAngle, 180], 'stable');
    for iAngle = 1:length(AngleList)
        WriteText(GeoFile, [{...
            'Mesh.MshFileVersion = 4.1; Mesh.Binary = 0; Mesh.ElementOrder = 1; Mesh.ScalingFactor = 1;', ...
            sprintf('Merge "%s.stl";', StlBase), ...
            sprintf('ClassifySurfaces{%g*Pi/180, 1, 1, Pi};', AngleList(iAngle)), ...
            'CreateGeometry;', ...
            sprintf('Mesh.MeshSizeMin = %g;', SizeMin), ...
            sprintf('Mesh.MeshSizeMax = %g;', SizeMm), ...
            'Mesh.MeshSizeFromCurvature = 0;'}, ...
            geoRefine, ...
            {'Mesh 2;', ...
            sprintf('Save "%s_remesh.msh";', StlBase)}]);
        try
            bst_gmsh('Run', GeoFile, '');
            break;
        catch e
            if (iAngle == length(AngleList))
                rethrow(e);
            end
            strWarning = sprintf('Surface "%s" could not be remeshed preserving edges sharper than %g degrees: sharp edges were not preserved.', StlBase, FeatureAngle);
        end
    end
    [node, elem, tri] = bst_gmsh('ReadMsh', MshFile);
    % Keep only the nodes used by the triangles
    iUsed = unique(tri(:,1:3));
    newIndex = zeros(size(node,1), 1);
    newIndex(iUsed) = 1:length(iUsed);
    Vertices = node(iUsed, :);
    Faces = newIndex(tri(:,1:3));
end


%% ===== GET REFINE FIELD =====
% Script lines for the graded refinement around points: field iField = distance to the points, field iField+1 = element size
function geo = GetRefineField(iField, RefinePoints, OPTIONS)
    nPoints = size(RefinePoints, 1);
    geo = cell(1, nPoints);
    for k = 1:nPoints
        geo{k} = sprintf('Point(iPoint0 + %d) = {%.6f, %.6f, %.6f};', k - 1, RefinePoints(k,:) .* 1000);
    end
    % First point: first tag not used by the geometry
    geo = [{'iPoint0 = newp;'}, geo];
    geo{end+1} = sprintf('Field[%d] = Distance; Field[%d].PointsList = {iPoint0:iPoint0 + %d};', iField, iField, nPoints - 1);
    geo{end+1} = sprintf('Field[%d] = Threshold; Field[%d].InField = %d; Field[%d].SizeMin = %g; Field[%d].SizeMax = %g; Field[%d].DistMin = %g; Field[%d].DistMax = %g;', ...
                         iField + 1, iField + 1, iField, iField + 1, OPTIONS.RefineMin, iField + 1, OPTIONS.RefineMax, iField + 1, OPTIONS.RefineDistMin, iField + 1, OPTIONS.RefineDistMax);
    % Beyond DistMax: no constraint from this field (the element size of each tissue applies)
    geo{end+1} = sprintf('Field[%d].StopAtDistMax = 1;', iField + 1);
end


%% ===== WRITE MESH GEO =====
function WriteMeshGeo(GeoFile, nLayers, LayerSizes, RefinePoints, OPTIONS)
    switch lower(OPTIONS.Algorithm)
        case 'delaunay',  alg3d = 1;
        case 'frontal',   alg3d = 4;
        case 'hxt',       alg3d = 10;
        otherwise,        error(['Unknown 3D algorithm: ' OPTIONS.Algorithm]);
    end
    geo = {'Mesh.MshFileVersion = 4.1; Mesh.Binary = 0; Mesh.ElementOrder = 1; Mesh.ScalingFactor = 1;', 'Mesh.SaveAll = 0;', 'Geometry.Tolerance = 1e-6;', ...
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
        geo = [geo, GetRefineField(nLayers + 1, RefinePoints, OPTIONS)];
        iFields = [iFields, nLayers + 2];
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


%% ===== BOUNDARY SURFACE =====
% Faces of a set of tetrahedra that belong to only one tetrahedron, oriented outwards
function [Vertices, Faces] = GetBoundarySurface(node, elem)
    allFaces = [elem(:,[1 2 3]); elem(:,[1 2 4]); elem(:,[1 3 4]); elem(:,[2 3 4])];
    oppNode  = [elem(:,4); elem(:,3); elem(:,2); elem(:,1)];
    [uFaces, iFirst, iFace] = unique(sort(allFaces, 2), 'rows');
    iBoundary = iFirst(accumarray(iFace, 1) == 1);
    Faces = allFaces(iBoundary, :);
    % Orient each face away from the opposite node of its tetrahedron
    a = node(Faces(:,1),:);
    n = cross(node(Faces(:,2),:) - a, node(Faces(:,3),:) - a, 2);
    iFlip = (dot(n, node(oppNode(iBoundary),:) - a, 2) > 0);
    Faces(iFlip, :) = Faces(iFlip, [1 3 2]);
    % Keep only the vertices used by the boundary
    iUsed = unique(Faces(:));
    newIndex = zeros(size(node,1), 1);
    newIndex(iUsed) = 1:length(iUsed);
    Vertices = node(iUsed, :);
    Faces = newIndex(Faces);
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


%% ===== NEW TEMPORARY FOLDER =====
% New empty folder in the temporary folder of Brainstorm: an existing folder is never reused
function TmpDir = NewTmpDir()
    for i = 1:100
        [tmp, UniqueId] = fileparts(tempname);
        TmpDir = bst_fullfile(bst_get('BrainstormTmpDir'), ['gmsh_' UniqueId]);
        % mkdir also returns 1 if the folder exists (created by another process in the meantime)
        [isOk, errMsg, errId] = mkdir(TmpDir);
        if isOk && ~strcmp(errId, 'MATLAB:MKDIR:DirectoryExists')
            return;
        end
    end
    error('Impossible to create a new temporary folder for gmsh.');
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
