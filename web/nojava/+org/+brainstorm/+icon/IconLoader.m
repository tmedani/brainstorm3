classdef IconLoader
% ICONLOADER: MATLAB version of the Java class org.brainstorm.icon.IconLoader (web interface, no Java).
%
% Each icon only keeps the name of its file: the browser displays web/client/public/icons/<name>.svg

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

properties (Constant)
    ICON_APP                   = javax.swing.ImageIcon('icon/bstico.png');
    ICON_OBJECT                = javax.swing.ImageIcon('icon/iconObject.gif');
    ICON_FOLDER_OPEN           = javax.swing.ImageIcon('icon/iconFolderOpen.gif');
    ICON_FOLDER_CLOSE          = javax.swing.ImageIcon('icon/iconFolderClose.gif');
    ICON_LOADING               = javax.swing.ImageIcon('icon/iconLoading.gif');
    ICON_SUBJECTDB             = javax.swing.ImageIcon('icon/iconSubjectDB.gif');
    ICON_SUBJECT               = javax.swing.ImageIcon('icon/iconSubject.gif');
    ICON_ANATOMY               = javax.swing.ImageIcon('icon/iconMri.gif');
    ICON_VOLATLAS              = javax.swing.ImageIcon('icon/iconMriAtlas.gif');
    ICON_VOLCT                 = javax.swing.ImageIcon('icon/iconCt.gif');
    ICON_VOLPET                = javax.swing.ImageIcon('icon/iconPet.gif');
    ICON_SURFACE               = javax.swing.ImageIcon('icon/iconSurface.gif');
    ICON_SURFACE_CORTEX        = javax.swing.ImageIcon('icon/iconCortexCut.gif');
    ICON_SURFACE_SCALP         = javax.swing.ImageIcon('icon/iconScalp.gif');
    ICON_SURFACE_OUTERSKULL    = javax.swing.ImageIcon('icon/iconOuterSkull.gif');
    ICON_SURFACE_INNERSKULL    = javax.swing.ImageIcon('icon/iconInnerSkull.gif');
    ICON_STUDYDB_COND          = javax.swing.ImageIcon('icon/iconStudyDBCond.gif');
    ICON_STUDYDB_SUBJ          = javax.swing.ImageIcon('icon/iconStudyDBSubj.gif');
    ICON_STUDY                 = javax.swing.ImageIcon('icon/iconStudy.gif');
    ICON_STUDYSUBJECT          = javax.swing.ImageIcon('icon/iconSubject.gif');
    ICON_DATA                  = javax.swing.ImageIcon('icon/iconEeg.gif');
    ICON_DATA_LIST             = javax.swing.ImageIcon('icon/iconEegList.gif');
    ICON_CHANNEL               = javax.swing.ImageIcon('icon/iconChannel.gif');
    ICON_HEADMODEL             = javax.swing.ImageIcon('icon/iconHeadModel.gif');
    ICON_RESULTS               = javax.swing.ImageIcon('icon/iconResult.gif');
    ICON_RESULTS_LIST          = javax.swing.ImageIcon('icon/iconResultList.gif');
    ICON_RESULTS_LINK          = javax.swing.ImageIcon('icon/iconResultLink.gif');
    ICON_DEFAULT_STUDY         = javax.swing.ImageIcon('icon/iconDefaultStudy.gif');
    ICON_IMAGE                 = javax.swing.ImageIcon('icon/iconImage.gif');
    ICON_VIDEO                 = javax.swing.ImageIcon('icon/iconVideo.png');
    ICON_NOISECOV              = javax.swing.ImageIcon('icon/iconNoiseCov.gif');
    ICON_DIPOLES               = javax.swing.ImageIcon('icon/iconDipoles.gif');
    ICON_TIMEFREQ              = javax.swing.ImageIcon('icon/iconTimefreq.gif');
    ICON_TIMEFREQ_LIST         = javax.swing.ImageIcon('icon/iconTimefreqList.gif');
    ICON_HILBERT               = javax.swing.ImageIcon('icon/iconHilbert.gif');
    ICON_MATRIX                = javax.swing.ImageIcon('icon/iconMatrix.gif');
    ICON_MATRIX_LIST           = javax.swing.ImageIcon('icon/iconMatrixList.gif');
    ICON_EMPTY                 = javax.swing.ImageIcon('icon/iconEmpty.gif');
    ICON_CONNECT1              = javax.swing.ImageIcon('icon/iconConnect1.gif');
    ICON_CONNECTN              = javax.swing.ImageIcon('icon/iconConnectN.gif');
    ICON_PAC                   = javax.swing.ImageIcon('icon/iconPac.gif');
    ICON_PDATA                 = javax.swing.ImageIcon('icon/iconPData.gif');
    ICON_PRESULTS              = javax.swing.ImageIcon('icon/iconPResult.gif');
    ICON_PTIMEFREQ             = javax.swing.ImageIcon('icon/iconPTimefreq.gif');
    ICON_PSPECTRUM             = javax.swing.ImageIcon('icon/iconPSpectrum.gif');
    ICON_PHILBERT              = javax.swing.ImageIcon('icon/iconPHilbert.gif');
    ICON_PCONNECT1             = javax.swing.ImageIcon('icon/iconPConnect1.gif');
    ICON_PCONNECTN             = javax.swing.ImageIcon('icon/iconPConnectN.gif');
    ICON_PPAC                  = javax.swing.ImageIcon('icon/iconPPac.gif');
    ICON_PMATRIX               = javax.swing.ImageIcon('icon/iconPMatrix.gif');
    ICON_FIBERS                = javax.swing.ImageIcon('icon/iconFibers.gif');
    ICON_FEM                   = javax.swing.ImageIcon('icon/iconFem.gif');
    ICON_COLORMAP_GREY         = javax.swing.ImageIcon('icon/iconColormapGrey.gif');
    ICON_COLORMAP_BONE         = javax.swing.ImageIcon('icon/iconColormapBone.gif');
    ICON_COLORMAP_PINK         = javax.swing.ImageIcon('icon/iconColormapPink.gif');
    ICON_COLORMAP_COPPER       = javax.swing.ImageIcon('icon/iconColormapCopper.gif');
    ICON_COLORMAP_HOT          = javax.swing.ImageIcon('icon/iconColormapHot.gif');
    ICON_COLORMAP_HOT2         = javax.swing.ImageIcon('icon/iconColormapHot2.gif');
    ICON_COLORMAP_COOL         = javax.swing.ImageIcon('icon/iconColormapCool.gif');
    ICON_COLORMAP_HSV          = javax.swing.ImageIcon('icon/iconColormapHsv.gif');
    ICON_COLORMAP_JET          = javax.swing.ImageIcon('icon/iconColormapJet.gif');
    ICON_COLORMAP_JETINV       = javax.swing.ImageIcon('icon/iconColormapJetInv.gif');
    ICON_COLORMAP_RBW          = javax.swing.ImageIcon('icon/iconColormapRbw.gif');
    ICON_COLORMAP_PARULA       = javax.swing.ImageIcon('icon/iconColormapParula.gif');
    ICON_COLORMAP_NEUROSPEED   = javax.swing.ImageIcon('icon/iconColormapNeurospeed.gif');
    ICON_COLORMAP_RAINRAMP     = javax.swing.ImageIcon('icon/iconColormapRainramp.gif');
    ICON_COLORMAP_NIH          = javax.swing.ImageIcon('icon/iconColormapNih.gif');
    ICON_COLORMAP_NIHFIRE      = javax.swing.ImageIcon('icon/iconColormapNihFire.gif');
    ICON_COLORMAP_SPECTRUM     = javax.swing.ImageIcon('icon/iconColormapSpectrum.gif');
    ICON_COLORMAP_GE           = javax.swing.ImageIcon('icon/iconColormapGe.gif');
    ICON_COLORMAP_ATLAS        = javax.swing.ImageIcon('icon/iconColormapAtlas.gif');
    ICON_COLORMAP_CLUSTER      = javax.swing.ImageIcon('icon/iconColormapCluster.gif');
    ICON_COLORMAP_CUSTOM       = javax.swing.ImageIcon('icon/iconColormapCustom.gif');
    ICON_COLORMAP_RECORDINGS   = javax.swing.ImageIcon('icon/iconColormapRecordings.gif');
    ICON_COLORMAP_SOURCES      = javax.swing.ImageIcon('icon/iconColormapSources.gif');
    ICON_COLORMAP_ANATOMY      = javax.swing.ImageIcon('icon/iconColormapAnatomy.gif');
    ICON_COLORMAP_STAT         = javax.swing.ImageIcon('icon/iconColormapStat.gif');
    ICON_COLORMAP_TIME         = javax.swing.ImageIcon('icon/iconColormapTime.gif');
    ICON_COLORMAP_TIMEFREQ     = javax.swing.ImageIcon('icon/iconColormapTimefreq.gif');
    ICON_COLORMAP_CONNECT      = javax.swing.ImageIcon('icon/iconColormapConnect.gif');
    ICON_COLORMAP_PAC          = javax.swing.ImageIcon('icon/iconColormapPac.gif');
    ICON_COLORMAP_TPAC         = javax.swing.ImageIcon('icon/iconColormapTpac.gif');
    ICON_COLORMAP_GIN          = javax.swing.ImageIcon('icon/iconColormapGin.gif');
    ICON_COLORMAP_OVUN         = javax.swing.ImageIcon('icon/iconColormapOvun.gif');
    ICON_COLORMAP_MANDRILL     = javax.swing.ImageIcon('icon/iconColormapMandrill.gif');
    ICON_COLORMAP_MAGMA        = javax.swing.ImageIcon('icon/iconColormapMagma.gif');
    ICON_COLORMAP_ROYAL_GRAMMA = javax.swing.ImageIcon('icon/iconColormapRoyalGramma.gif');
    ICON_COLORMAP_VIRIDIS      = javax.swing.ImageIcon('icon/iconColormapViridis.gif');
    ICON_COLORMAP_VIRIDIS2     = javax.swing.ImageIcon('icon/iconColormapViridis2.gif');
    ICON_COLORMAP_DORY         = javax.swing.ImageIcon('icon/iconColormapDory.gif');
    ICON_COLORMAP_TURBO        = javax.swing.ImageIcon('icon/iconColormapTurbo.gif');
    ICON_CHANNEL_GOOD          = javax.swing.ImageIcon('icon/iconChannelGood.gif');
    ICON_CHANNEL_BAD           = javax.swing.ImageIcon('icon/iconChannelBad.gif');
    ICON_GOOD                  = javax.swing.ImageIcon('icon/iconGood.gif');
    ICON_BAD                   = javax.swing.ImageIcon('icon/iconBad.gif');
    ICON_GOODBAD               = javax.swing.ImageIcon('icon/iconGoodBad.gif');
    ICON_NEUTRAL               = javax.swing.ImageIcon('icon/iconNeutral.gif');
    ICON_NEXT_SUBJECT          = javax.swing.ImageIcon('icon/iconNextSubject.gif');
    ICON_NEXT_CONDITION        = javax.swing.ImageIcon('icon/iconNextCondition.gif');
    ICON_NEXT_DATA             = javax.swing.ImageIcon('icon/iconNextData.gif');
    ICON_PREVIOUS_SUBJECT      = javax.swing.ImageIcon('icon/iconPreviousSubject.gif');
    ICON_PREVIOUS_CONDITION    = javax.swing.ImageIcon('icon/iconPreviousCondition.gif');
    ICON_PREVIOUS_DATA         = javax.swing.ImageIcon('icon/iconPreviousData.gif');
    ICON_ALIGN_CHANNELS        = javax.swing.ImageIcon('icon/iconAlignChannels.gif');
    ICON_ALIGN_SURFACES        = javax.swing.ImageIcon('icon/iconAlignSurface.gif');
    ICON_ATLAS                 = javax.swing.ImageIcon('icon/iconAtlas.gif');
    ICON_AXES                  = javax.swing.ImageIcon('icon/iconAxes.gif');
    ICON_CHANNEL_LABEL         = javax.swing.ImageIcon('icon/iconChannelLabel.gif');
    ICON_ECOG                  = javax.swing.ImageIcon('icon/iconEcog.gif');
    ICON_SEEG                  = javax.swing.ImageIcon('icon/iconSeeg.gif');
    ICON_NEW_SEL               = javax.swing.ImageIcon('icon/iconNewSel.gif');
    ICON_NEW_IND               = javax.swing.ImageIcon('icon/iconNewInd.gif');
    ICON_CHECK_ALIGN           = javax.swing.ImageIcon('icon/iconCheckAlign.gif');
    ICON_CONDITION             = javax.swing.ImageIcon('icon/iconCondition.gif');
    ICON_CONTACTSHEET          = javax.swing.ImageIcon('icon/iconContactSheet.gif');
    ICON_CORTEX                = javax.swing.ImageIcon('icon/iconCortex.gif');
    ICON_RESULT                = javax.swing.ImageIcon('icon/iconResult.gif');
    ICON_RESULT_KERNEL         = javax.swing.ImageIcon('icon/iconResultKernel.gif');
    ICON_DELETE                = javax.swing.ImageIcon('icon/iconDelete.gif');
    ICON_DISPLAY               = javax.swing.ImageIcon('icon/iconDisplay.gif');
    ICON_DOCK                  = javax.swing.ImageIcon('icon/iconDock.gif');
    ICON_DOWNSAMPLE            = javax.swing.ImageIcon('icon/iconDownsample.gif');
    ICON_DOWNLOAD              = javax.swing.ImageIcon('icon/iconDownload.gif');
    ICON_EDIT                  = javax.swing.ImageIcon('icon/iconEdit.gif');
    ICON_EXPLORER              = javax.swing.ImageIcon('icon/iconExplorer.gif');
    ICON_TERMINAL              = javax.swing.ImageIcon('icon/iconTerminal.gif');
    ICON_FLIP                  = javax.swing.ImageIcon('icon/iconFlip.gif');
    ICON_FUSION                = javax.swing.ImageIcon('icon/iconFusion.gif');
    ICON_GRID_X                = javax.swing.ImageIcon('icon/iconGridX.gif');
    ICON_GRID_Y                = javax.swing.ImageIcon('icon/iconGridY.gif');
    ICON_HISTOGRAM             = javax.swing.ImageIcon('icon/iconHistogram.gif');
    ICON_LABELS                = javax.swing.ImageIcon('icon/iconLabels.gif');
    ICON_LAYOUT_SHOWALL        = javax.swing.ImageIcon('icon/iconLayoutShowAll.gif');
    ICON_LAYOUT_TILE           = javax.swing.ImageIcon('icon/iconLayoutTile.gif');
    ICON_LAYOUT_SELECT         = javax.swing.ImageIcon('icon/iconLayoutSelect.gif');
    ICON_LAYOUT_WEIGHT         = javax.swing.ImageIcon('icon/iconLayoutWeight.gif');
    ICON_LAYOUT_FULLAREA       = javax.swing.ImageIcon('icon/iconLayoutFullarea.gif');
    ICON_LAYOUT_CASCADE        = javax.swing.ImageIcon('icon/iconLayoutCascade.gif');
    ICON_LAYOUT_NONE           = javax.swing.ImageIcon('icon/iconLayoutNone.gif');
    ICON_SCREEN1               = javax.swing.ImageIcon('icon/iconScreen1.gif');
    ICON_SCREEN2               = javax.swing.ImageIcon('icon/iconScreen2.gif');
    ICON_MATLAB                = javax.swing.ImageIcon('icon/iconMatlab.gif');
    ICON_MATLAB_IMPORT         = javax.swing.ImageIcon('icon/iconMatlabImport.gif');
    ICON_MATLAB_EXPORT         = javax.swing.ImageIcon('icon/iconMatlabExport.gif');
    ICON_MATLAB_CONTROLS       = javax.swing.ImageIcon('icon/iconMatlabControls.gif');
    ICON_MOVE_CHANNEL          = javax.swing.ImageIcon('icon/iconMoveChannel.gif');
    ICON_MOVIE                 = javax.swing.ImageIcon('icon/iconMovie.gif');
    ICON_PLOTEDIT              = javax.swing.ImageIcon('icon/iconPlotEdit.gif');
    ICON_RECYCLE               = javax.swing.ImageIcon('icon/iconRecycle.gif');
    ICON_RELOAD                = javax.swing.ImageIcon('icon/iconReload.gif');
    ICON_RESET                 = javax.swing.ImageIcon('icon/iconReset.gif');
    ICON_RESIZE                = javax.swing.ImageIcon('icon/iconResize.gif');
    ICON_ROTATE                = javax.swing.ImageIcon('icon/iconRotate.gif');
    ICON_RUN                   = javax.swing.ImageIcon('icon/iconRun.gif');
    ICON_SAVE                  = javax.swing.ImageIcon('icon/iconSave.gif');
    ICON_SCOUT_NEW             = javax.swing.ImageIcon('icon/iconScoutNew.gif');
    ICON_SCOUT_SEL             = javax.swing.ImageIcon('icon/iconScoutSel.gif');
    ICON_SCOUT_ALL             = javax.swing.ImageIcon('icon/iconScoutAll.gif');
    ICON_SCOUT_TR100           = javax.swing.ImageIcon('icon/iconScoutTransp100.gif');
    ICON_SCOUT_TR70            = javax.swing.ImageIcon('icon/iconScoutTransp70.gif');
    ICON_SCOUT_TR0             = javax.swing.ImageIcon('icon/iconScoutTransp0.gif');
    ICON_SCOUT_TEXT            = javax.swing.ImageIcon('icon/iconScoutText.gif');
    ICON_SCOUT_CONTOUR         = javax.swing.ImageIcon('icon/iconScoutContour.gif');
    ICON_SLICES                = javax.swing.ImageIcon('icon/iconSlices.gif');
    ICON_SNAPSHOT              = javax.swing.ImageIcon('icon/iconSnapshot.gif');
    ICON_SPECTRUM              = javax.swing.ImageIcon('icon/iconSpectrum.gif');
    ICON_SURFACE_ADD           = javax.swing.ImageIcon('icon/iconSurfaceAdd.gif');
    ICON_SURFACE_REMOVE        = javax.swing.ImageIcon('icon/iconSurfaceRemove.gif');
    ICON_TOPOGRAPHY            = javax.swing.ImageIcon('icon/iconTopography.gif');
    ICON_TOPO_NOINTERP         = javax.swing.ImageIcon('icon/iconTopoNoInterp.gif');
    ICON_2DLAYOUT              = javax.swing.ImageIcon('icon/icon2DLayout.gif');
    ICON_TS_DISPLAY            = javax.swing.ImageIcon('icon/iconTSDisplay.gif');
    ICON_TS_EXPORT             = javax.swing.ImageIcon('icon/iconTSExport.gif');
    ICON_TS_NEW                = javax.swing.ImageIcon('icon/iconTSNew.gif');
    ICON_TS_DISPLAY_MODE       = javax.swing.ImageIcon('icon/iconTSDisplayMode.gif');
    ICON_MONTAGE_MENU          = javax.swing.ImageIcon('icon/iconMontageMenu.gif');
    ICON_WARNING               = javax.swing.ImageIcon('icon/iconWarning.gif');
    ICON_ZOOM_PLUS             = javax.swing.ImageIcon('icon/iconZoomPlus.gif');
    ICON_ZOOM_MINUS            = javax.swing.ImageIcon('icon/iconZoomMinus.gif');
    ICON_ZOOM                  = javax.swing.ImageIcon('icon/iconZoom.gif');
    ICON_SCROLL_UP             = javax.swing.ImageIcon('icon/iconScrollUp.gif');
    ICON_SCROLL_DOWN           = javax.swing.ImageIcon('icon/iconScrollDown.gif');
    ICON_SCROLL_LEFT           = javax.swing.ImageIcon('icon/iconScrollLeft.gif');
    ICON_SCROLL_RIGHT          = javax.swing.ImageIcon('icon/iconScrollRight.gif');
    ICON_TS_SELECTION          = javax.swing.ImageIcon('icon/iconTSSelection.gif');
    ICON_TS_SYNCRO             = javax.swing.ImageIcon('icon/iconTSSynchro.gif');
    ICON_FLIPY                 = javax.swing.ImageIcon('icon/iconFlipY.gif');
    ICON_Y_UP                  = javax.swing.ImageIcon('icon/iconYup.gif');
    ICON_Y_DOWN                = javax.swing.ImageIcon('icon/iconYdown.gif');
    ICON_ALLCOMP               = javax.swing.ImageIcon('icon/iconAllComp.gif');
    ICON_KEYBOARD              = javax.swing.ImageIcon('icon/iconKeyboard.gif');
    ICON_EEG_NEW               = javax.swing.ImageIcon('icon/iconEegNew.gif');
    ICON_FOLDER_NEW            = javax.swing.ImageIcon('icon/iconFolderNew.gif');
    ICON_SUBJECT_NEW           = javax.swing.ImageIcon('icon/iconSubjectNew.gif');
    ICON_MODIF_BAD             = javax.swing.ImageIcon('icon/iconModifBad.gif');
    ICON_COPY                  = javax.swing.ImageIcon('icon/iconCopy.gif');
    ICON_CUT                   = javax.swing.ImageIcon('icon/iconCut.gif');
    ICON_PASTE                 = javax.swing.ImageIcon('icon/iconPaste.gif');
    ICON_MRI_FLIP              = javax.swing.ImageIcon('icon/iconMriFlip.gif');
    ICON_MRI_PERMUTE           = javax.swing.ImageIcon('icon/iconMriPermute.gif');
    ICON_MRI_ROTATE            = javax.swing.ImageIcon('icon/iconMriRotate.gif');
    ICON_FID_LPA               = javax.swing.ImageIcon('icon/iconFiducialLpa.gif');
    ICON_FID_LPA_OK            = javax.swing.ImageIcon('icon/iconFiducialLpaOk.gif');
    ICON_FID_RPA               = javax.swing.ImageIcon('icon/iconFiducialRpa.gif');
    ICON_FID_RPA_OK            = javax.swing.ImageIcon('icon/iconFiducialRpaOk.gif');
    ICON_FID_NAS               = javax.swing.ImageIcon('icon/iconFiducialNas.gif');
    ICON_FID_NAS_OK            = javax.swing.ImageIcon('icon/iconFiducialNasOk.gif');
    ICON_OK                    = javax.swing.ImageIcon('icon/iconOk.gif');
    ICON_TRANSLATION_X         = javax.swing.ImageIcon('icon/iconTranslationX.gif');
    ICON_TRANSLATION_Y         = javax.swing.ImageIcon('icon/iconTranslationY.gif');
    ICON_TRANSLATION_Z         = javax.swing.ImageIcon('icon/iconTranslationZ.gif');
    ICON_ROTATION_X            = javax.swing.ImageIcon('icon/iconRotationX.gif');
    ICON_ROTATION_Y            = javax.swing.ImageIcon('icon/iconRotationY.gif');
    ICON_ROTATION_Z            = javax.swing.ImageIcon('icon/iconRotationZ.gif');
    ICON_RESIZE_X              = javax.swing.ImageIcon('icon/iconResizeX.gif');
    ICON_RESIZE_Y              = javax.swing.ImageIcon('icon/iconResizeY.gif');
    ICON_RESIZE_Z              = javax.swing.ImageIcon('icon/iconResizeZ.gif');
    ICON_X                     = javax.swing.ImageIcon('icon/iconX.gif');
    ICON_Y                     = javax.swing.ImageIcon('icon/iconY.gif');
    ICON_PROJECT_ELECTRODES    = javax.swing.ImageIcon('icon/iconProjectElectrodes.gif');
    ICON_BRIGHTNESS_PLUS       = javax.swing.ImageIcon('icon/iconBrightnessPlus.gif');
    ICON_BRIGHTNESS_MINUS      = javax.swing.ImageIcon('icon/iconBrightnessMinus.gif');
    ICON_LASSO                 = javax.swing.ImageIcon('icon/iconLasso.gif');
    ICON_LASSO_MINUS           = javax.swing.ImageIcon('icon/iconLassoMinus.gif');
    ICON_LASSO_PLUS            = javax.swing.ImageIcon('icon/iconLassoPlus.gif');
    ICON_CURVE_MINUS           = javax.swing.ImageIcon('icon/iconCurveMinus.gif');
    ICON_CURVE_PLUS            = javax.swing.ImageIcon('icon/iconCurvePlus.gif');
    ICON_VIEW_SCOUT_IN_MRI     = javax.swing.ImageIcon('icon/iconViewScoutInMri.gif');
    ICON_EDIT_SCOUT_IN_MRI     = javax.swing.ImageIcon('icon/iconEditScoutInMri.gif');
    ICON_MENU                  = javax.swing.ImageIcon('icon/iconMenu.gif');
    ICON_MENU_LEFT             = javax.swing.ImageIcon('icon/iconMenuLeft.gif');
    ICON_MENU_LEFT_TS          = javax.swing.ImageIcon('icon/iconMenuLeftTs.gif');
    ICON_FIND_MAX              = javax.swing.ImageIcon('icon/iconFindMax.gif');
    ICON_COLOR_SELECTION       = javax.swing.ImageIcon('icon/iconColorSelection.gif');
    ICON_PROPERTIES            = javax.swing.ImageIcon('icon/iconProperties.gif');
    ICON_AVG_REF               = javax.swing.ImageIcon('icon/iconAvgRef.gif');
    ICON_LOBE                  = javax.swing.ImageIcon('icon/iconLobe.gif');
    ICON_LOG                   = javax.swing.ImageIcon('icon/iconLog.gif');
    ICON_PLUS                  = javax.swing.ImageIcon('icon/iconPlus.gif');
    ICON_MINUS                 = javax.swing.ImageIcon('icon/iconMinus.gif');
    ICON_SEEG_SPHERE           = javax.swing.ImageIcon('icon/iconSeegSphere.gif');
    ICON_SEEG_SPHERE_PLUS      = javax.swing.ImageIcon('icon/iconSeegSpherePlus.gif');
    ICON_SEEG_SPHERE_MINUS     = javax.swing.ImageIcon('icon/iconSeegSphereMinus.gif');
    ICON_SEEG_DEPTH            = javax.swing.ImageIcon('icon/iconSeegDepth.gif');
    ICON_SEEG_DEPTH_PLUS       = javax.swing.ImageIcon('icon/iconSeegDepthPlus.gif');
    ICON_SEEG_DEPTH_MINUS      = javax.swing.ImageIcon('icon/iconSeegDepthMinus.gif');
    ICON_PLOTLY                = javax.swing.ImageIcon('icon/iconPlotly.gif');
    ICON_SPIKE_SORTING         = javax.swing.ImageIcon('icon/iconSpikeSorting.gif');
    ICON_EVT_TYPE              = javax.swing.ImageIcon('icon/iconEvtType.gif');
    ICON_EVT_TYPE_ADD          = javax.swing.ImageIcon('icon/iconEvtTypeAdd.gif');
    ICON_EVT_TYPE_DEL          = javax.swing.ImageIcon('icon/iconEvtTypeDel.gif');
    ICON_EVT_OCCUR             = javax.swing.ImageIcon('icon/iconEvtOccur.gif');
    ICON_EVT_OCCUR_ADD         = javax.swing.ImageIcon('icon/iconEvtOccurAdd.gif');
    ICON_EVT_OCCUR_DEL         = javax.swing.ImageIcon('icon/iconEvtOccurDel.gif');
    ICON_RAW_DATA              = javax.swing.ImageIcon('icon/iconRawData.gif');
    ICON_RAW_FOLDER_OPEN       = javax.swing.ImageIcon('icon/iconRawFolderOpen.gif');
    ICON_RAW_FOLDER_CLOSE      = javax.swing.ImageIcon('icon/iconRawFolderClose.gif');
    ICON_PROCESS               = javax.swing.ImageIcon('icon/iconProcess.gif');
    ICON_PROCESS_SELECT        = javax.swing.ImageIcon('icon/iconProcessSelect.gif');
    ICON_ARROW_UP              = javax.swing.ImageIcon('icon/iconArrowUp.gif');
    ICON_ARROW_DOWN            = javax.swing.ImageIcon('icon/iconArrowDown.gif');
    ICON_ARROW_LEFT            = javax.swing.ImageIcon('icon/iconArrowLeft.gif');
    ICON_ARROW_RIGHT           = javax.swing.ImageIcon('icon/iconArrowRight.gif');
    ICON_PIPELINE_LIST         = javax.swing.ImageIcon('icon/iconPipelineList.gif');
end
methods (Static)
    function icon = scaleIcon(icon, varargin)
        % The browser scales the icons
    end
end
end
