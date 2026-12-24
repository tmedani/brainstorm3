function test_window(name)
% TEST_WINDOW: Windows for tests/e2e/layout.test.js. Called in the panel "Command" of the page.
%
% USAGE:  test_window(name)    : Open this window
%         test_window('list')  : Displays "LIST a,b,c"

% Authors: Takfarinas Medani, 2026

    S  = bst_get('StudyWithCondition', 'Subject01/Sim');
    sS = bst_get('Subject', 1);
    switch (name)
        case 'list'
            names = regexp(fileread([mfilename('fullpath') '.m']), 'case ''(\w+)''', 'tokens');
            names = cellfun(@(c)c{1}, names, 'UniformOutput', 0);
            fprintf('LIST %s\n', strjoin(names(~strcmp(names, 'list')), ','));
        case 'preferences'
            gui_show('panel_options','JavaWindow','Brainstorm preferences',[],1,0,0);
        case 'protocol'
            gui_edit_protocol('create');
        case 'subject'
            db_edit_subject(1);
        case 'channel'
            gui_edit_channel(S.Channel(1).FileName);
        case 'montage'
            h = view_timeseries(S.Data(1).FileName, 'EEG');
            panel_montage('EditMontages', h);
        case 'mriedit'
            view_mri(sS.Anatomy(1).FileName, 'EditMri');
        case 'mrifid'
            view_mri(sS.Anatomy(1).FileName, 'EditFiducials');
        case 'headmodel'
            gui_show_dialog('Compute head model', @panel_headmodel, 1, [], 1, 1, 0, 0, 0, 0);
        case 'inverse'
            gui_show_dialog('Compute sources', @panel_inverse_2018, 1, [], {'EEG','MEG'}, 0, 'surface', 100, 600);
        case 'grid'
            gui_show_dialog('Volume source grid', @panel_sourcegrid, 0, [], sS.Surface(sS.iCortex).FileName);
        case 'bem'
            gui_show_dialog('BEM surfaces options', @panel_bem);
        case 'openmeeg'
            O = bst_get('OpenMEEGOptions');
            O.BemNames = {'Scalp','Skull','Brain'};
            O.BemCond = [1 .0125 1];
            O.BemSelect = [1 1 1];
            gui_show_dialog('OpenMEEG options', @panel_openmeeg, 1, [], O);
        case 'duneuro'
            O = bst_get('DuneuroOptions');
            O.MEGMethod = 'duneuro';
            O.EEGMethod = 'duneuro';
            O.ECOGMethod = '';
            O.SEEGMethod = '';
            O.FemFile = 'Subject01/tess_fem_test.mat';
            TissueLabels = {'white','gray','csf','skull','scalp'};
            P = bst_get('ProtocolInfo');
            save(fullfile(P.SUBJECTS, bst_fileparts(sS.FileName), 'tess_fem_test.mat'), 'TissueLabels');
            O.FemFile = [bst_fileparts(sS.FileName) '/tess_fem_test.mat'];
            O.FemNames = {'white','gray','csf','skull','scalp'};
            O.FemCond = [.14 .33 1.79 .008 .43];
            O.FemSelect = [1 1 1 1 1];
            O.isMeg = 1;
            O.isEeg = 1;
            O.isEcog = 0;
            O.isSeeg = 0;
            O.isAdaptative = 0;
            O.UseTensor = 0;
            gui_show_dialog('DUNEuro options', @panel_duneuro, 1, [], O);
        case 'importdata'
            sF = in_fopen(file_fullpath(S.Data(1).FileName), 'BST-DATA');
            gui_show_dialog('Import', @panel_import_data, 1, [], sF, in_bst_channel(S.Channel(1).FileName));
        case 'ascii'
            gui_show_dialog('Import EEG data', @panel_import_ascii, [], [], 'EEG-ASCII');
        case 'pet'
            gui_show_dialog('PET', @panel_import_pet, 1, [], 5, 1);
        case 'pipeline'
            panel_process_select('ShowPanelForFile', {S.Data(1).FileName}, {'process_bandpass', 'process_psd', 'process_timefreq'});
        case 'opticalflow'
            gui_show_dialog('Compute optical flow', @panel_opticalflow, 0, [], (0:99)/1000);
        case 'search'
            gui_show_dialog('Search Database', @panel_search_database, 0, [], []);
        case 'noisecov'
            O = struct('timeSamples', (0:999)/1000, 'nFiles', 2, 'nBlocks', 2, 'nChannels', 60, 'freq', .001, 'isDataCov', 0);
            O.ChannelTypes = {'EEG'};
            gui_show_dialog('Noise covariance', @panel_noisecov, 1, [], O);
        case 'timefreqopt'
            panel_process_select('ShowPanelForFile', {S.Data(1).FileName}, {'process_timefreq'});
        case 'electrodes'
            gui_show_dialog('SEEG/ECOG implantation', @panel_ieeg_implantation, 1, [], 1, 1, 1);
        case 'memory'
            bst_memory('UnloadAll');
            java_dialog('radio', 'Question', 'Title', [], {'First choice of the list', 'Second choice', 'Third'}, 1);
        case 'input'
            java_dialog('input', {'First value:', 'Second value of the list:', 'Third:'}, 'Values', [], {'1','2','3'});
        case 'combo'
            java_dialog('combo', 'Select one:', 'Title', [], arrayfun(@(k)sprintf('Element %d with a long name of the list', k), 1:80, 'UniformOutput', 0));
        case 'checkbox'
            java_dialog('checkbox', 'Select:', 'Title', [], arrayfun(@(k)sprintf('Element %d', k), 1:60, 'UniformOutput', 0), ones(1,60));
        case 'colormap'
            view_surface_data([], S.Result(find([S.Result.isLink], 1)).FileName);
            bst_colormaps('SetMaxCustom', 'source');
        case 'report'
            bst_report('Start', S.Data(1).FileName);
            bst_report('Warning', 'process_bandpass', S.Data(1).FileName, 'One warning');
            R = bst_report('Save', S.Data(1).FileName);
            bst_report('Open', R);
        case 'files'
            java_getfile('open', 'Import EEG/MEG recordings...', '', 'multiple', 'files_and_dirs', bst_get('FileFilters', 'data'), 'EEG-CTF');
        case 'text'
            view_text(repmat(['One long line of text 1234567890 ' 10], 1, 60), 'Title');
        otherwise
            error('Unknown window: %s', name);
    end
end
