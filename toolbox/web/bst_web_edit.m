function bst_web_edit(target)
% BST_WEB_EDIT: Forms of the web interface: new protocol, new subject, preferences.
%
% USAGE:  bst_web_edit('Protocol') : Same options as gui_edit_protocol('create')
%         bst_web_edit('Subject')  : Same options as db_edit_subject()
%         bst_web_edit('Preferences') : The options of panel_options.m that are used by the web interface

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

global GlobalData;
if strcmpi(target, 'Preferences')
    EditPreferences();
    return;
end
% Same texts as in panel_protocol_editor.m and panel_subject_editor.m
anatomyOptions = {'No, use individual anatomy', ...
                  'Yes, use protocol''s default anatomy'};
channelOptions = {'No, use one channel file per acquisition run (MEG/EEG)', ...
                  'Yes, use one channel file per subject (one run per subject)', ...
                  'Yes, use only one global channel file'};
switch lower(target)
    case 'protocol'
        wndTitle  = 'Create new protocol';
        nameLabel = 'Protocol name:';
        name      = sprintf('Protocol%02d', length(GlobalData.DataBase.ProtocolInfo) + 1);
        isAnat    = 0;
        iChannel  = 0;
    case 'subject'
        ProtocolInfo = bst_get('ProtocolInfo');
        if isempty(ProtocolInfo)
            error('No selected protocol');
        elseif bst_get('ReadOnly')
            error('BstWeb:ReadOnly', 'This protocol is open in read-only mode: it cannot be modified.');
        end
        wndTitle  = 'Create new subject';
        nameLabel = 'Subject name:';
        name      = sprintf('Subject%02d', bst_get('SubjectCount') + 1);
        isAnat    = double(ProtocolInfo.UseDefaultAnat);
        iChannel  = double(ProtocolInfo.UseDefaultChannel);
    otherwise
        error(['Unknown target: ' target]);
end

% Ask until the name is correct
while true
    fields = {struct('kind', 'text',  'name', 'name', 'label', nameLabel, 'value', name), ...
              struct('kind', 'radio', 'name', 'anatomy', 'label', 'Default anatomy:', 'choices', {anatomyOptions}, 'value', isAnat + 1), ...
              struct('kind', 'radio', 'name', 'channel', 'label', 'Default channel file: (includes the SSP/ICA projectors)', 'choices', {channelOptions}, 'value', iChannel + 1)};
    answer = bst_web('Ask', struct('type', 'form', 'title', wndTitle, 'fields', {fields}));
    if isempty(answer)
        return;
    end
    name     = strtrim(char(answer.name));
    isAnat   = double(answer.anatomy) - 1;
    iChannel = double(answer.channel) - 1;
    errMsg = CheckName(target, name);
    if ~isempty(errMsg)
        name = file_standardize(name);
        java_dialog('error', errMsg, wndTitle);
    elseif (iChannel == 0) || ConfirmChannel(iChannel)
        break;
    else
        iChannel = 0;
    end
end

% Create
bst_memory('UnloadAll', 'Forced');
switch lower(target)
    case 'protocol'
        bst_progress('start', 'Creating new protocol', 'Copying default anatomy...');
        gui_brainstorm('CreateProtocol', name, isAnat, iChannel);
    case 'subject'
        db_add_subject(name, [], isAnat, iChannel);
end
panel_protocols('UpdateTree');
db_save();
bst_progress('stop');
end


%% ===== PREFERENCES =====
% Not in this list, because the browser does it: smooth graphics, downsampling, OpenGL, interface scaling, Java look and feel.
% The memory warnings exist only when the desktop interface starts.
function EditPreferences()
    global GlobalData;
    ProcessOptions = bst_get('ProcessOptions');
    [engine, engines] = bst_get('ContainerEngine');
    section = @(label)struct('kind', 'section', 'name', '', 'label', label);
    check   = @(name, label, value, help)struct('kind', 'check', 'name', name, 'label', label, 'value', logical(value), 'help', help);
    fields = {section('System'), ...
        check('AutoUpdates',         'Automatic updates of the plugins',          bst_get('AutoUpdates'), 'Update a plugin when a new version is available. Brainstorm itself is not updated from the browser.'), ...
        check('DisplayGFP',          'Display GFP over time series',              bst_get('DisplayGFP'), 'Global field power: green line under the recordings'), ...
        check('ForceMatCompression', 'Force mat-files compression (slower)',      bst_get('ForceMatCompression'), 'The files saved in the database are smaller')};
    if ~ispc
        fields{end+1} = check('SystemCopy', 'Use system calls to copy/move files', bst_get('SystemCopy'), 'Use the commands cp and mv instead of the functions of MATLAB');
    end
    fields = [fields, { ...
        check('ShowProcessTooltip',  'Show process path as tooltip in Pipeline editor', bst_get('ShowProcessTooltip'), 'Useful to write new processes'), ...
        section('Folders'), ...
        struct('kind', 'path', 'name', 'BrainstormTmpDir', 'label', 'Brainstorm temporary directory:', 'value', bst_get('BrainstormTmpDir'), 'target', 'dirs'), ...
        check('EmptyTempFolder', 'Empty the temporary directory now', false, 'Delete the temporary files after a confirmation'), ...
        struct('kind', 'path', 'name', 'BrainSuiteDir',    'label', 'BrainSuite installation folder:', 'value', bst_get('BrainSuiteDir'), 'target', 'dirs'), ...
        struct('kind', 'path', 'name', 'PythonExe',        'label', 'Python executable:',              'value', bst_get('PythonExe'), 'target', 'files'), ...
        section('Processing'), ...
        check('UseSigProcToolbox', 'Use Signal Processing Toolbox (Matlab)', bst_get('UseSigProcToolbox'), 'If selected, some processes use the functions of this toolbox. Else, they use only the functions of Brainstorm.'), ...
        struct('kind', 'text', 'name', 'BlockSize', 'label', 'Memory block size in MiB (default: 100 MiB):', 'value', num2str(ProcessOptions.MaxBlockSize * 8 / 1024 / 1024)), ...
        section('Containers'), ...
        struct('kind', 'select', 'name', 'ContainerEngine', 'label', 'Container engine command:', 'choices', {engines}, 'value', max([1, find(strcmpi(engine, engines), 1)])), ...
        check('ContainerUseGpu', 'Try to use GPU with container engine', bst_get('ContainerUseGpu'), '')}];
    answer = bst_web('Ask', struct('type', 'form', 'title', 'Brainstorm preferences', 'fields', {fields}));
    if isempty(answer)
        return;
    end
    bst_progress('start', 'Brainstorm preferences', 'Applying preferences...');
    for name = {'AutoUpdates', 'DisplayGFP', 'ForceMatCompression', 'SystemCopy', 'ShowProcessTooltip', 'UseSigProcToolbox', 'ContainerUseGpu'}
        if isfield(answer, name{1})
            bst_set(name{1}, double(answer.(name{1})));
        end
    end
    GlobalData.Program.ProcessMenuCache = struct();
    bst_set('ContainerEngine', engines{double(answer.ContainerEngine)});
    % Same limits as in panel_options.m: between 1 MB and 1 TB
    blockSize = str2double(answer.BlockSize);
    if (blockSize >= 1) && (blockSize <= 1e6)
        ProcessOptions = bst_get('ProcessOptions');
        ProcessOptions.MaxBlockSize = blockSize * 1024 * 1024 / 8;
        bst_set('ProcessOptions', ProcessOptions);
    else
        java_dialog('warning', 'The memory block size must be a number between 1 and 1000000. This option was not changed.');
    end
    % Before the change of folder: the files of a new folder are never deleted
    if answer.EmptyTempFolder
        EmptyTempFolder();
    end
    SetTmpDir(strtrim(char(answer.BrainstormTmpDir)));
    SetBrainSuiteDir(strtrim(char(answer.BrainSuiteDir)));
    SetPython(strtrim(char(answer.PythonExe)));
    db_save();
    bst_progress('stop');
end

% Without the desktop windows, gui_brainstorm('EmptyTempFolder', 1) does not ask any question: ask it here
function EmptyTempFolder()
    TmpDir = bst_get('BrainstormTmpDir');
    list = dir(TmpDir);
    list = setdiff({list.name}, {'.', '..'});
    if isempty(list)
        java_dialog('msgbox', 'The temporary directory is already empty.', 'Delete temporary files');
        return;
    end
    strList = sprintf(' - %s\n', list{1:min(15,end)});
    if (length(list) > 15)
        strList = [strList ' - ...' 10];
    end
    isConfirmed = java_dialog('confirm', [sprintf('The temporary directory contains %d file(s):', length(list)) 10 TmpDir 10 10 strList 10 ...
        'They might still be in use from other processes.' 10 'Delete all these files now?'], 'Delete temporary files');
    if isConfirmed
        gui_brainstorm('EmptyTempFolder', 0);
    end
end

% Same tests as in panel_options.m
function SetTmpDir(newDir)
    dbDir = bst_get('BrainstormDbDir');
    if file_compare(bst_get('BrainstormTmpDir'), newDir)
        return;
    elseif isempty(newDir)
        bst_set('BrainstormTmpDir', '');
    elseif file_compare(newDir, dbDir)
        java_dialog('warning', 'Your temporary and database directories must be different.');
    elseif dir_contains(newDir, dbDir)
        java_dialog('warning', 'Your temporary directory cannot contain your database directory.');
    elseif file_exist(newDir) || mkdir(newDir)
        bst_set('BrainstormTmpDir', newDir);
    else
        java_dialog('warning', 'Could not create temporary directory.');
    end
end

function SetBrainSuiteDir(newDir)
    if file_compare(bst_get('BrainSuiteDir'), newDir)
        return;
    elseif ~isempty(newDir) && ~file_exist(bst_fullfile(newDir, 'bdp'))
        java_dialog('warning', 'Selected folder does not contain a valid BrainSuite install (missing "bdp" folder). Ignoring...');
    else
        bst_set('BrainSuiteDir', newDir);
    end
end

function SetPython(newExe)
    if isequal(bst_get('PythonExe'), newExe) || (isempty(newExe) && isempty(bst_get('PythonExe')))
        return;
    elseif ~isempty(newExe) && ~file_exist(newExe)
        java_dialog('warning', 'The Python executable does not exist. Ignoring...');
        return;
    end
    bst_set('PythonExe', newExe);
    try
        bst_python_ver(newExe);
        bst_python_init('Initialize', 1);
    catch
        java_dialog('warning', 'Close Brainstorm and start it again for the new Python executable.');
    end
end


%% ===== CHECK NAME =====
function errMsg = CheckName(target, name)
    errMsg = '';
    if isempty(name)
        errMsg = ['You must specify a ' lower(target) ' name.'];
    elseif ~strcmp(file_standardize(name), name)
        errMsg = 'Use only letters, numbers, "-" and "_" in this name.';
    elseif strcmpi(target, 'protocol')
        if ~isempty(bst_get('Protocol', name)) || file_exist(bst_fullfile(bst_get('BrainstormDbDir'), name))
            errMsg = ['Protocol "' name '" already exists.'];
        end
    elseif ~isempty(bst_get('Subject', name, 1))
        errMsg = ['Subject "' name '" already exists.'];
    end
end


%% ===== CONFIRM CHANNEL OPTION =====
% Short version of the warnings of panel_protocol_editor.m
function isOk = ConfirmChannel(iChannel)
    if (iChannel == 1)
        msg = ['We do not recommend using this option anymore.' 10 10 ...
               'The channel file contains the linear operators (SSP, ICA, re-referencing operator): ' ...
               'a spatial filter applied to one file is applied to all the files of the subject.'];
    else
        msg = ['Warning: We do not recommend this option.' 10 10 ...
               'If all the subjects share the same channel file, they also share the head model, ' ...
               'the noise covariance and the inverse solution.'];
    end
    res  = java_dialog('question', [msg 10 10 'Are you sure you want to select this option?'], 'Warning', [], {'Confirm', 'Cancel'}, 'Cancel');
    isOk = strcmpi(res, 'Confirm');
end
