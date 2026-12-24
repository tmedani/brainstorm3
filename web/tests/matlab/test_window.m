function test_window(name)
% TEST_WINDOW: Windows for tests/e2e/layout.test.js. Called in the panel "Command" of the page.
%
% USAGE:  test_window(name)    : Open this window
%         test_window('list')  : Displays "LIST a,b,c"
%         test_window('dialogs') : Same, only the windows with a result. When they are closed, displays "RESULT" and the values

% Authors: Takfarinas Medani, 2026

    S  = bst_get('StudyWithCondition', 'Subject01/Sim');
    sS = bst_get('Subject', 1);
    switch (name)
        case 'dialogs'
            % Windows with a result: explicit list, to see immediately if one is missing
            names = {'headmodel', 'inverse', 'grid', 'bem', 'openmeeg', 'duneuro', 'femname', 'femselect', 'femcond', 'wmne', ...
                     'inverse2009', 'inverse2016', 'conditions', 'tfoptions', 'pca', 'bids', 'importdata', 'ascii', 'pet', ...
                     'opticalflow', 'search', 'noisecov', 'electrodes'};
            fprintf('LIST %s\n', strjoin(names, ','));
        case 'list'
            names = regexp(fileread([mfilename('fullpath') '.m']), 'case ''(\w+)''', 'tokens');
            names = cellfun(@(c)c{1}, names, 'UniformOutput', 0);
            fprintf('LIST %s\n', strjoin(names(~ismember(names, {'list', 'dialogs'})), ','));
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
            Show('Compute head model', @panel_headmodel, 1, [], 1, 1, 0, 0, 0, 0);
        case 'inverse'
            Show('Compute sources', @panel_inverse_2018, 1, [], {'EEG','MEG'}, 0, 'surface', 100, 600);
        case 'grid'
            Show('Volume source grid', @panel_sourcegrid, 0, [], sS.Surface(sS.iCortex).FileName);
        case 'bem'
            Show('BEM surfaces options', @panel_bem);
        case 'openmeeg'
            O = bst_get('OpenMEEGOptions');
            O.BemNames = {'Scalp','Skull','Brain'};
            O.BemCond = [1 .0125 1];
            O.BemSelect = [1 1 1];
            Show('OpenMEEG options', @panel_openmeeg, 1, [], O);
        case 'duneuro'
            O = bst_get('DuneuroOptions');
            O.MEGMethod = 'duneuro';
            O.EEGMethod = 'duneuro';
            O.ECOGMethod = '';
            O.SEEGMethod = '';
            O.FemFile = CreateFem(sS);
            O.FemNames = {'white','gray','csf','skull','scalp'};
            O.FemCond = [.14 .33 1.79 .008 .43];
            O.FemSelect = [1 1 1 1 1];
            O.isMeg = 1;
            O.isEeg = 1;
            O.isEcog = 0;
            O.isSeeg = 0;
            O.isAdaptative = 0;
            O.UseTensor = 0;
            Show('DUNEuro options', @panel_duneuro, 1, [], O);
        case 'femname'
            Show('Edit tissue labels', @panel_femname, 1, [], struct('FemFile', CreateFem(sS)));
        case 'femselect'
            Show('Refine FEM mesh', @panel_femselect, 1, [], CreateFem(sS));
        case 'femcond'
            Show('FEM conductivities', @panel_femcond, 1, [], struct('FemFile', CreateFem(sS)));
        case 'wmne'
            O = bst_wmne();
            O.flagSourceOrient = [2 0 0 0];
            Show('Minimum norm options', @panel_wmne, 1, [], O, {'EEG'});
        case 'inverse2009'
            Show('Compute sources', @panel_inverse, 1, [], {'EEG'}, 0, 'surface');
        case 'inverse2016'
            Show('Compute sources', @panel_inverse_2016, 1, [], {'EEG'}, 0, 'surface', 100, 600);
        case 'conditions'
            Show('Conditions selection', @panel_eeglab_cond, 1, [], {'type', 'side'}, {{'a', 'b'}, {'left', 'right'}});
        case 'tfoptions'
            Show('Options', @panel_timefreq_options, 1, [], panel_process_select('GetProcess', 'process_timefreq'), bst_process('GetInputStruct', S.Data(1).FileName));
        case 'pca'
            Show('PCA options', @panel_pca, 1, [], panel_process_select('GetProcess', 'process_extract_scout'), bst_process('GetInputStruct', S.Data(1).FileName));
        case 'bids'
            Show('BIDS metadata', @panel_export_bids, 1, [], panel_process_select('GetProcess', 'process_export_bids'), bst_process('GetInputStruct', S.Data(1).FileName));
        case 'importdata'
            sF = in_fopen(file_fullpath(S.Data(1).FileName), 'BST-DATA');
            Show('Import', @panel_import_data, 1, [], sF, in_bst_channel(S.Channel(1).FileName));
        case 'ascii'
            Show('Import EEG data', @panel_import_ascii, [], [], 'EEG-ASCII');
        case 'pet'
            Show('PET', @panel_import_pet, 1, [], 5, 1);
        case 'pipeline'
            panel_process_select('ShowPanelForFile', {S.Data(1).FileName}, {'process_bandpass', 'process_psd', 'process_timefreq'});
        case 'opticalflow'
            Show('Compute optical flow', @panel_opticalflow, 0, [], (0:99)/1000);
        case 'search'
            Show('Search Database', @panel_search_database, 0, [], []);
        case 'noisecov'
            O = struct('timeSamples', (0:999)/1000, 'nFiles', 2, 'nBlocks', 2, 'nChannels', 60, 'freq', .001, 'isDataCov', 0);
            O.ChannelTypes = {'EEG'};
            Show('Noise covariance', @panel_noisecov, 1, [], O);
        case 'timefreqopt'
            panel_process_select('ShowPanelForFile', {S.Data(1).FileName}, {'process_timefreq'});
        case 'electrodes'
            Show('SEEG/ECOG implantation', @panel_ieeg_implantation, 1, [], 1, 1, 1);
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


%% ===== WINDOW WITH A RESULT =====
function Show(varargin)
    s = gui_show_dialog(varargin{:});
    str = jsonencode(s);
    fprintf('RESULT %s\n', str(1:min(end,200)));
end


%% ===== FILE WITH THE NAMES OF THE TISSUES =====
function FemFile = CreateFem(sSubject)
    P = bst_get('ProtocolInfo');
    TissueLabels = {'white','gray','csf','skull','scalp'};
    FemFile = [bst_fileparts(sSubject.FileName) '/tess_fem_test.mat'];
    save(fullfile(P.SUBJECTS, FemFile), 'TissueLabels');
end
