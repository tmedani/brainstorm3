function varargout = panel_femgmsh(varargin)
% PANEL_FEMGMSH: Options for the generation of a FEM mesh with gmsh (interactive window).
%
% USAGE:  [bstPanelNew, panelName] = panel_femgmsh('CreatePanel', sInput)
%                          OPTIONS = panel_femgmsh('GetPanelContents')
%                           nElem = panel_femgmsh('EstimateElements', Surfs, OPTIONS)
%
% INPUTS:
%    - sInput.Surfs     : Surfaces to mesh, sorted from inner to outer (see process_fem_mesh_gmsh('LoadSurfaces'))
%    - sInput.iSubject  : Index of the subject (used to list the surfaces available for the refinement)
%    - sInput.OPTIONS   : Initial meshing options (see process_fem_mesh_gmsh('GetDefaultOptions'))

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


%% ===== CREATE PANEL =====
function [bstPanelNew, panelName] = CreatePanel(sInput)  %#ok<DEFNU>
    panelName = 'FemGmshOptions';
    % Java initializations
    import java.awt.*;
    import javax.swing.*;
    % Inputs
    Surfs   = sInput.Surfs;
    OPTIONS = sInput.OPTIONS;
    nLayers = length(Surfs);
    LabelList  = {'white', 'gray', 'brain', 'csf', 'skull', 'scalp'};
    LayerSizes = process_fem_mesh_gmsh('GetLayerSizes', {Surfs.Label}, OPTIONS);
    % Surfaces available for the graded refinement
    sSubject = bst_get('Subject', sInput.iSubject);
    iRefine = find(~strcmpi({sSubject.Surface.SurfaceType}, 'FEM'));
    RefineFiles = [{''}, {sSubject.Surface(iRefine).FileName}];
    RefineNames = [{'(none)'}, {sSubject.Surface(iRefine).Comment}];

    % Create main panel
    jPanelNew = gui_river();

    % ===== LAYERS =====
    jPanelLayers = gui_river([4,4], [3,15,10,10], 'Layers (inner to outer)');
        gui_component('label', jPanelLayers, '',    '<HTML><B>Surface</B>', [], [], [], []);
        gui_component('label', jPanelLayers, 'tab', '<HTML><B>Tissue label</B>', [], [], [], []);
        gui_component('label', jPanelLayers, 'tab', '<HTML><B>Size (mm)</B>', [], [], [], []);
        jComboLabel = javaArray('javax.swing.JComboBox', nLayers);
        jTextSize   = javaArray('javax.swing.JTextField', nLayers);
        for i = 1:nLayers
            [tmp, fBase] = bst_fileparts(Surfs(i).FileName);
            gui_component('label', jPanelLayers, 'br', sprintf('%d. %s', i, fBase), [], [], [], []);
            jComboLabel(i) = gui_component('combobox', jPanelLayers, 'tab', [], {LabelList}, [], [], []);
            jComboLabel(i).setEditable(1);
            jComboLabel(i).setSelectedItem(Surfs(i).Label);
            java_setcb(jComboLabel(i), 'ActionPerformedCallback', @(h,ev)LabelChanged_Callback(i));
            jTextSize(i) = gui_component('texttime', jPanelLayers, 'tab', num2str(LayerSizes(i)), [], [], [], []);
            java_setcb(jTextSize(i), 'KeyReleasedCallback', @(h,ev)UpdateEstimate());
        end
    jPanelNew.add('br hfill', jPanelLayers);

    % ===== SURFACES =====
    jPanelSurf = gui_river([4,4], [3,15,10,10], 'Surfaces');
        jCheckRemesh = gui_component('checkbox', jPanelSurf, '', 'Remesh the surfaces with gmsh', [], '', [], []);
        jCheckRemesh.setSelected(OPTIONS.Remesh);
        gui_component('label', jPanelSurf, 'br', '    Preserve edges sharper than (degrees): ', [], [], [], []);
        jTextAngle = gui_component('texttime', jPanelSurf, 'tab', num2str(OPTIONS.FeatureAngle), [], [], [], []);
    jPanelNew.add('br hfill', jPanelSurf);

    % ===== GRADED REFINEMENT =====
    jPanelRefine = gui_river([4,4], [3,15,10,10], 'Graded refinement');
        gui_component('label', jPanelRefine, '', 'Refine near surface: ', [], [], [], []);
        jComboRefine = gui_component('combobox', jPanelRefine, 'tab hfill', [], {RefineNames}, [], [], []);
        gui_component('label', jPanelRefine, 'br', 'Size near the surface (mm): ', [], [], [], []);
        jTextRefMin = gui_component('texttime', jPanelRefine, 'tab', num2str(OPTIONS.RefineMin), [], [], [], []);
        gui_component('label', jPanelRefine, 'br', 'Distance range (mm): ', [], [], [], []);
        jTextRefDistMin = gui_component('texttime', jPanelRefine, 'tab', num2str(OPTIONS.RefineDistMin), [], [], [], []);
        gui_component('label', jPanelRefine, '', ' - ', [], [], [], []);
        jTextRefDistMax = gui_component('texttime', jPanelRefine, '', num2str(OPTIONS.RefineDistMax), [], [], [], []);
    jPanelNew.add('br hfill', jPanelRefine);

    % ===== VOLUME MESH =====
    jPanelVol = gui_river([4,4], [3,15,10,10], 'Volume mesh');
        gui_component('label', jPanelVol, '', 'Default element size (mm): ', [], [], [], []);
        jTextGlobal = gui_component('texttime', jPanelVol, 'tab', num2str(OPTIONS.GlobalSize), [], [], [], []);
        gui_component('label', jPanelVol, 'br', '3D algorithm: ', [], [], [], []);
        jComboAlg = gui_component('combobox', jPanelVol, 'tab', [], {{'Delaunay', 'HXT (parallel)', 'Frontal'}}, ...
            '<HTML><B>HXT</B>: fastest, fewest flat elements (default)<BR><B>Delaunay</B>: follows the requested sizes and the graded refinement most closely', [], []);
        jComboAlg.setSelectedIndex(find(strcmpi(OPTIONS.Algorithm, {'delaunay', 'hxt', 'frontal'})) - 1);
        jCheckOptim  = gui_component('checkbox', jPanelVol, 'br', 'Optimize (gmsh)', [], '', [], []);
        jCheckOptim.setSelected(OPTIONS.Optimize);
        jCheckNetgen = gui_component('checkbox', jPanelVol, '', 'Optimize (Netgen)', [], '', [], []);
        jCheckNetgen.setSelected(OPTIONS.OptimizeNetgen);
        gui_component('label', jPanelVol, '', '   Passes: ', [], [], [], []);
        jTextPasses = gui_component('texttime', jPanelVol, '', num2str(OPTIONS.OptimizePasses), [], [], [], []);
        gui_component('label', jPanelVol, 'br', 'Element order: ', [], [], [], []);
        jComboOrder = gui_component('combobox', jPanelVol, 'tab', [], {{'1 (linear)', '2 (quadratic, .msh only)'}}, [], [], []);
        jComboOrder.setSelectedIndex(OPTIONS.Order - 1);
        gui_component('label', jPanelVol, 'br', 'Number of threads: ', [], [], [], []);
        jTextThreads = gui_component('texttime', jPanelVol, 'tab', num2str(OPTIONS.NumThreads), [], [], [], []);
        jCheckExport = gui_component('checkbox', jPanelVol, 'br', 'Save a copy of the mesh in gmsh format (.msh)', [], '', [], []);
        jCheckExport.setSelected(OPTIONS.ExportMsh);
    jPanelNew.add('br hfill', jPanelVol);

    % ===== ESTIMATE AND CHECKS =====
    jLabelEstimate = gui_component('label', jPanelNew, 'br', ' ', [], [], [], []);
    jLabelCheck    = gui_component('label', jPanelNew, 'br', ' ', [], [], [], []);

    % ===== VALIDATION BUTTONS =====
    gui_component('button', jPanelNew, 'br', 'Preview surfaces', [], [], @ButtonPreview_Callback, []);
    gui_component('button', jPanelNew, 'right', 'Cancel', [], [], @ButtonCancel_Callback, []);
    gui_component('button', jPanelNew, [], 'Generate', [], [], @ButtonOk_Callback, []);

    % ===== PANEL CREATION =====
    % Return a mutex to wait for panel close
    bst_mutex('create', panelName);
    % Controls list
    ctrl = struct('Surfs',           Surfs, ...
                  'OPTIONS',         OPTIONS, ...
                  'RefineFiles',     {RefineFiles}, ...
                  'jComboLabel',     jComboLabel, ...
                  'jTextSize',       jTextSize, ...
                  'jCheckRemesh',    jCheckRemesh, ...
                  'jTextAngle',      jTextAngle, ...
                  'jComboRefine',    jComboRefine, ...
                  'jTextRefMin',     jTextRefMin, ...
                  'jTextRefDistMin', jTextRefDistMin, ...
                  'jTextRefDistMax', jTextRefDistMax, ...
                  'jTextGlobal',     jTextGlobal, ...
                  'jComboAlg',       jComboAlg, ...
                  'jCheckOptim',     jCheckOptim, ...
                  'jCheckNetgen',    jCheckNetgen, ...
                  'jTextPasses',     jTextPasses, ...
                  'jComboOrder',     jComboOrder, ...
                  'jTextThreads',    jTextThreads, ...
                  'jCheckExport',    jCheckExport);
    % Create the BstPanel object that is returned by the function
    bstPanelNew = BstPanel(panelName, jPanelNew, ctrl);
    % Initial estimate
    UpdateEstimate();


%% =================================================================================
%  === INTERNAL CALLBACKS ==========================================================
%  =================================================================================
    %% ===== CANCEL BUTTON =====
    function ButtonCancel_Callback(varargin)
        % Close panel without saving (release mutex automatically)
        gui_hide(panelName);
    end

    %% ===== GENERATE BUTTON =====
    function ButtonOk_Callback(varargin)
        % Check the values before closing the panel
        try
            GetOptions(ctrl);
        catch e
            bst_error(e.message, 'Generate FEM mesh (gmsh)', 0);
            return;
        end
        % Release mutex and keep the panel opened
        bst_mutex('release', panelName);
        gui_release_dialog(panelName);
    end

    %% ===== PREVIEW BUTTON =====
    function ButtonPreview_Callback(varargin)
        % Check the surfaces
        [isOk, errMsg] = bst_gmsh('CheckSurfaces', Surfs);
        if isOk
            jLabelCheck.setText('<HTML><FONT color="#008000">Surfaces are closed and nested.</FONT>');
        else
            jLabelCheck.setText(['<HTML><FONT color="#C00000">' errMsg '</FONT>']);
        end
        % Display all the surfaces in the same figure
        Colors = lines(nLayers);
        hFig = [];
        for iLayer = 1:nLayers
            hFig = view_surface_matrix(Surfs(iLayer).Vertices, Surfs(iLayer).Faces, 0.6, Colors(iLayer,:), hFig);
        end
        set(hFig, 'Name', 'gmsh: input surfaces');
    end

    %% ===== LABEL CHANGED =====
    function LabelChanged_Callback(iLayer)
        % Set the default size for this label
        Label = strtrim(lower(char(jComboLabel(iLayer).getSelectedItem())));
        if isvarname(Label) && isfield(OPTIONS.TissueSizes, Label)
            jTextSize(iLayer).setText(num2str(OPTIONS.TissueSizes.(Label)));
        end
        UpdateEstimate();
    end

    %% ===== UPDATE ESTIMATE =====
    function UpdateEstimate()
        try
            sOptions = GetOptions(ctrl);
            nEstim = EstimateElements(Surfs, sOptions);
            jLabelEstimate.setText(sprintf('<HTML>Estimated number of elements: <B>~%dk</B>', round(nEstim / 1000)));
        catch
            jLabelEstimate.setText('<HTML>Estimated number of elements: <FONT color="#C00000">invalid sizes</FONT>');
        end
    end
end


%% =================================================================================
%  === EXTERNAL CALLBACKS ==========================================================
%  =================================================================================
%% ===== GET PANEL CONTENTS =====
function OPTIONS = GetPanelContents() %#ok<DEFNU>
    ctrl = bst_get('PanelControls', 'FemGmshOptions');
    if isempty(ctrl)
        OPTIONS = [];
        return;
    end
    OPTIONS = GetOptions(ctrl);
end


%% ===== ESTIMATE NUMBER OF ELEMENTS =====
% Volume of each layer divided by the volume of a regular tetrahedron of edge = effective element size
% The effective edge length of the gmsh Delaunay meshes is about 1.3 times the requested size (empirical)
function nElem = EstimateElements(Surfs, OPTIONS)
    EdgeFactor = 1.3;
    LayerSizes = process_fem_mesh_gmsh('GetLayerSizes', {Surfs.Label}, OPTIONS) ./ 1000 .* EdgeFactor;
    vol = zeros(1, length(Surfs));
    for i = 1:length(Surfs)
        V = Surfs(i).Vertices;
        F = Surfs(i).Faces;
        vol(i) = abs(sum(dot(V(F(:,1),:), cross(V(F(:,2),:), V(F(:,3),:), 2), 2)) / 6);
    end
    volLayer = diff([0, vol]);
    nElem = sum(volLayer ./ (LayerSizes.^3 ./ (6 * sqrt(2))));
end


%% ===== GET OPTIONS FROM THE CONTROLS =====
function OPTIONS = GetOptions(ctrl)
    OPTIONS = ctrl.OPTIONS;
    nLayers = length(ctrl.jTextSize);
    % Layers
    OPTIONS.TissueLabels = cell(1, nLayers);
    OPTIONS.LayerSizes = zeros(1, nLayers);
    for i = 1:nLayers
        OPTIONS.TissueLabels{i} = strtrim(lower(char(ctrl.jComboLabel(i).getSelectedItem())));
        OPTIONS.LayerSizes(i) = ReadValue(ctrl.jTextSize(i), ['size of layer ' num2str(i)]);
        if isempty(OPTIONS.TissueLabels{i})
            error(['Empty tissue label for layer ' num2str(i) '.']);
        end
    end
    % Surfaces
    OPTIONS.Remesh       = ctrl.jCheckRemesh.isSelected();
    OPTIONS.FeatureAngle = ReadValue(ctrl.jTextAngle, 'feature angle');
    % Graded refinement
    OPTIONS.RefineSurfFile = ctrl.RefineFiles{ctrl.jComboRefine.getSelectedIndex() + 1};
    OPTIONS.RefineMin      = ReadValue(ctrl.jTextRefMin, 'refinement size');
    OPTIONS.RefineDistMin  = ReadValue(ctrl.jTextRefDistMin, 'refinement distance');
    OPTIONS.RefineDistMax  = ReadValue(ctrl.jTextRefDistMax, 'refinement distance');
    % Volume mesh
    OPTIONS.GlobalSize     = ReadValue(ctrl.jTextGlobal, 'default element size');
    AlgList = {'delaunay', 'hxt', 'frontal'};
    OPTIONS.Algorithm      = AlgList{ctrl.jComboAlg.getSelectedIndex() + 1};
    OPTIONS.Optimize       = ctrl.jCheckOptim.isSelected();
    OPTIONS.OptimizeNetgen = ctrl.jCheckNetgen.isSelected();
    OPTIONS.OptimizePasses = max(1, round(ReadValue(ctrl.jTextPasses, 'number of passes')));
    OPTIONS.Order          = ctrl.jComboOrder.getSelectedIndex() + 1;
    OPTIONS.NumThreads     = max(1, round(ReadValue(ctrl.jTextThreads, 'number of threads')));
    OPTIONS.ExportMsh      = ctrl.jCheckExport.isSelected();
end


%% ===== READ POSITIVE VALUE =====
function val = ReadValue(jText, strName)
    val = str2double(char(jText.getText()));
    if isnan(val) || (val <= 0)
        error(['Invalid value for the ' strName '.']);
    end
end
