function create_test_database(BstDir)
% CREATE_TEST_DATABASE: Create the small database used by the tests of the web interface.
%
% USAGE:  create_test_database(BstDir)
%
% The database contains one subject with the default anatomy and 65 simulated EEG channels:
% two recordings, one head model and one source file. The user folder is in the environment
% variable BST_WEB_HOME. The first time, Brainstorm downloads the default anatomy.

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
ProtocolName = 'WebTest';
if ~isempty(bst_get('Protocol', ProtocolName))
    gui_brainstorm('DeleteProtocol', ProtocolName);
end
gui_brainstorm('CreateProtocol', ProtocolName, 1, 0);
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
brainstorm stop
