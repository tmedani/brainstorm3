function create_test_database(BstDir)
% CREATE_TEST_DATABASE: Create the small database used by the tests of the web interface.
%
% USAGE:  create_test_database(BstDir)
%
% The user folder is in the environment variable BST_WEB_HOME. The first time, Brainstorm downloads the default anatomy.
%
% Protocol WebTest: one subject with the default anatomy and 65 simulated EEG channels,
% two recordings, one head model and one source file.
% Protocol WebValues: files with special values, see CreateValues.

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


cd(BstDir);
if usejava('jvm')
    java.lang.System.setProperty('user.home', getenv('BST_WEB_HOME'));
    brainstorm('server', 'local');
else
    % Same start as the web interface
    brainstorm('setpath');
    bst_web('Init', BstDir, 'local', []);
end
CreateValues(BstDir);
CreateProtocol('WebTest');
db_add_subject('Subject01', [], 1, 0);
iStudy = db_add_condition('Subject01', 'Sim');
% Channel file
ChannelMat = in_bst_channel(fullfile(BstDir, 'defaults', 'eeg', 'ICBM152', 'channel_10-10_65.mat'));
db_set_channel(iStudy, ChannelMat, 2, 0);
nChannels = length(ChannelMat.Channel);
% Recordings
rng(1);
DataMat = db_template('datamat');
DataMat.Time        = (-100:499) / 1000;
DataMat.F           = 1e-6 * (randn(nChannels,1) * exp(-((DataMat.Time - 0.1) / 0.02) .^ 2) * 5 + randn(nChannels, 600) * 0.3);
DataMat.Comment     = 'Sim ERP';
DataMat.ChannelFlag = ones(nChannels, 1);
DataMat.DataType    = 'recordings';
DataMat.Device      = 'sim';
DataMat.nAvg        = 1;
DataFile = db_add(iStudy, DataMat);
% Special characters and one bad channel
DataMat.Comment        = ['Moyenne "' char(233) 't' char(233) '" <b>50%</b> & more'];
DataMat.ChannelFlag(3) = -1;
db_add(iStudy, DataMat);
ComputeSources(iStudy, DataFile, nChannels);
brainstorm stop
end


%% ===== CREATE PROTOCOL =====
function CreateProtocol(ProtocolName)
    if ~isempty(bst_get('Protocol', ProtocolName))
        gui_brainstorm('DeleteProtocol', ProtocolName);
    end
    gui_brainstorm('CreateProtocol', ProtocolName, 1, 0);
end


%% ===== COMPUTE SOURCES =====
function ComputeSources(iStudy, DataFile, nChannels)
    % Noise covariance
    NoiseCovMat = db_template('noisecovmat');
    NoiseCovMat.NoiseCov = eye(nChannels) * 1e-13;
    NoiseCovMat.Comment  = 'Noise covariance';
    NoiseCovMat.nSamples = 600 * ones(nChannels);
    import_noisecov(iStudy, NoiseCovMat, 1);
    % Head model and sources
    sFile = bst_process('GetInputStruct', DataFile);
    bst_process('CallProcess', 'process_headmodel', sFile, [], 'sourcespace', 1, 'eeg', 2);
    bst_process('CallProcess', 'process_inverse_2018', sFile, [], 'output', 1, 'inverse', struct(...
        'Comment', 'MN: EEG', 'InverseMethod', 'minnorm', 'InverseMeasure', 'amplitude', 'SourceOrient', {{'fixed'}}, ...
        'Loose', 0.2, 'UseDepth', 1, 'WeightExp', 0.5, 'WeightLimit', 10, 'NoiseMethod', 'reg', 'NoiseReg', 0.1, ...
        'SnrMethod', 'fixed', 'SnrRms', 1e-6, 'SnrFixed', 3, 'ComputeKernel', 1, 'DataTypes', {{'EEG'}}));
end


%% ===== SPECIAL VALUES =====
% - Continuous file: the amplitude is 10 times higher in the second half, with a source kernel
% - Recordings with NaN and Inf values, and a bad trial
% - Source maps: one value for each scout (all negative, or with an overlap), map of latencies
% - Two folders with a group of trials of the same name
function CreateValues(BstDir)
    CreateProtocol('WebValues');
    [tmp, iSubject] = db_add_subject('Subject01', [], 1, 0); %#ok<ASGLU>
    ChannelMat = in_bst_channel(fullfile(BstDir, 'defaults', 'eeg', 'ICBM152', 'channel_10-10_65.mat'));
    nChannels  = length(ChannelMat.Channel);
    rng(2);
    % Continuous file
    DataMat = db_template('datamat');
    DataMat.Time        = (0:2399) / 200;
    DataMat.F           = 1e-6 * randn(nChannels, 2400) .* (1 + 9 * (DataMat.Time >= 6));
    DataMat.Comment     = 'Continuous';
    DataMat.ChannelFlag = ones(nChannels, 1);
    DataMat.DataType    = 'recordings';
    DataMat.Device      = 'sim';
    DataMat.nAvg        = 1;
    RawFile = fullfile(bst_get('BrainstormUserDir'), 'continuous.bst');
    export_data(DataMat, ChannelMat, RawFile, 'BST-BIN');
    RawFile = import_raw({RawFile}, 'BST-BIN', iSubject, db_template('ImportOptions'));
    [sStudy, iStudy] = bst_get('DataFile', RawFile{1}); %#ok<ASGLU>
    ComputeSources(iStudy, RawFile{1}, nChannels);

    % Recordings
    iStudy = db_add_condition('Subject01', 'Values');
    db_set_channel(iStudy, ChannelMat, 2, 0);
    DataMat.Time    = (0:299) / 1000;
    DataMat.F       = 1e-6 * randn(nChannels, 300);
    DataMat.Comment = 'Good trial';
    DataFile = db_add(iStudy, DataMat);
    DataMat.Comment = 'Bad trial';
    process_detectbad('SetTrialStatus', db_add(iStudy, DataMat), 1);
    DataMat.Comment      = 'Not finite';
    DataMat.F(2, 10:20)  = NaN;
    DataMat.F(4, 100)    = Inf;
    DataMat.F(5, 101)    = -Inf;
    db_add(iStudy, DataMat);

    % Source maps
    sSubject = bst_get('Subject', iSubject);
    CortexFile = sSubject.Surface(sSubject.iCortex).FileName;
    sCortex = in_tess_bst(CortexFile);
    iAtlas  = find(strcmpi({sCortex.Atlas.Name}, 'Desikan-Killiany'), 1);
    ResultsMat = db_template('resultsmat');
    ResultsMat.Comment       = 'Scouts';
    ResultsMat.Function      = 'mn';
    ResultsMat.Time          = DataMat.Time;
    ResultsMat.DataFile      = file_short(DataFile);
    ResultsMat.HeadModelType = 'surface';
    ResultsMat.SurfaceFile   = CortexFile;
    ResultsMat.nComponents   = 1;
    ResultsMat.Atlas         = sCortex.Atlas(iAtlas);
    nScouts = length(ResultsMat.Atlas.Scouts);
    ResultsMat.ImageGridAmp  = -1e-12 * ((1:nScouts)' + 10) * ones(1, 300);
    db_add(iStudy, ResultsMat);
    ResultsMat.Comment       = 'Latency';
    ResultsMat.Atlas         = [];
    ResultsMat.ColormapType  = 'time';
    ResultsMat.ImageGridAmp  = repmat(linspace(0, 0.299, size(sCortex.Vertices, 1))', 1, 300);
    db_add(iStudy, ResultsMat);
    % Three scouts, the second one covers the first one
    ResultsMat.Comment       = 'Overlap';
    ResultsMat.ColormapType  = [];
    ResultsMat.Atlas         = sCortex.Atlas(iAtlas);
    ResultsMat.Atlas.Scouts  = ResultsMat.Atlas.Scouts(1:3);
    ResultsMat.Atlas.Scouts(1).Vertices = 1;
    ResultsMat.Atlas.Scouts(2).Vertices = [1 2];
    ResultsMat.Atlas.Scouts(3).Vertices = 3;
    ResultsMat.ImageGridAmp  = 1e-12 * [10; 2; 4] * ones(1, 300);
    db_add(iStudy, ResultsMat);

    % Two folders with a group of trials of the same name
    DataMat.F = 1e-6 * randn(nChannels, 300);
    for name = {'GroupA', 'GroupB'}
        iStudy = db_add_condition('Subject01', name{1});
        db_set_channel(iStudy, ChannelMat, 2, 0);
        for i = 1:8
            DataMat.Comment = sprintf('Same name (#%d)', i);
            db_add(iStudy, DataMat);
        end
    end
end
