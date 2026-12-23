function varargout = bst_web_process( varargin )
% BST_WEB_PROCESS: Processes of the web interface.
%
% USAGE:   sFiles = bst_web_process('GetFiles', ids)                     : Files to process in the selected nodes
%          sProcs = bst_web_process('GetList', FileNames)                : All the processes for these files
%           sForm = bst_web_process('GetForm', ProcessName, FileNames)   : Options of a process
%          result = bst_web_process('Run', ProcessName, FileNames, sValues)
%
% The options of each process are described in its function GetDescription. The rules are the same as in
% panel_process_select.m. The values given to the process are identical to those of the desktop.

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


%% ===== GET FILES =====
% Number of files of each type, as in the box "Files to process"
function sFiles = GetFiles(ids) %#ok<DEFNU>
    nodes = bst_web_tree('GetNodes', ids);
    types = {'data', 'results', 'timefreq', 'matrix'};
    sFiles = struct();
    for i = 1:length(types)
        % Same as in panel_nodelist.m: without the bad trials
        [iStudies, iItems] = tree_dependencies(nodes, types{i}, [], 0);
        if isequal(iStudies, -10)
            error('Could not read the list of files.');
        end
        FileNames = cell(1, length(iStudies));
        for k = 1:length(iStudies)
            sStudy = bst_get('Study', iStudies(k));
            switch (types{i})
                case 'data',      FileNames{k} = sStudy.Data(iItems(k)).FileName;
                case 'results',   FileNames{k} = sStudy.Result(iItems(k)).FileName;
                case 'timefreq',  FileNames{k} = sStudy.Timefreq(iItems(k)).FileName;
                case 'matrix',    FileNames{k} = sStudy.Matrix(iItems(k)).FileName;
            end
        end
        sFiles.(types{i}) = FileNames;
    end
end


%% ===== GET INPUTS =====
function [sInputs, TimeVector] = GetInputs(FileNames)
    panel_process_select('ParseProcessFolder');
    % No files: processes that import files
    if isempty(FileNames)
        sInputs    = db_template('importfile');
        TimeVector = [];
        return;
    end
    sInputs = bst_process('GetInputStruct', FileNames);
    if isempty(sInputs) || (length(sInputs) ~= length(FileNames))
        error('The files to process changed in the database. Select them again.');
    end
    % Same test as in panel_process1.m
    if any(strcmpi({sInputs.FileType}, 'data')) && any(strcmpi({sInputs.FileType}, 'raw'))
        error('Cannot process imported data and raw recordings at the same time.');
    end
    TimeVector = in_bst(sInputs(1).FileName, 'Time');
end


%% ===== GET LIST =====
function sProcs = GetList(FileNames) %#ok<DEFNU>
    global GlobalData;
    sInputs = GetInputs(FileNames);
    All = GlobalData.Processes.All;
    sProcs = {};
    isPath = bst_get('ShowProcessTooltip');
    for i = 1:length(All)
        if (All(i).nInputs ~= 1) || isempty(All(i).SubGroup) || isequal(All(i).Index, 0)
            continue;
        end
        sProc = struct();
        sProc.name    = func2str(All(i).Function);
        sProc.comment = str_striptag(All(i).Comment);
        if iscell(All(i).SubGroup)
            sProc.group = All(i).SubGroup;
        else
            sProc.group = {All(i).SubGroup};
        end
        sProc.index      = All(i).Index;
        sProc.isSeparator = isequal(All(i).isSeparator, 1);
        if isPath
            sProc.path = which(sProc.name);
        end
        % Same tests as GetAvailableProcesses in panel_process_select.m
        sProc.reason = '';
        if ~ismember(sInputs(1).FileType, All(i).InputTypes)
            sProc.reason = 'Not for this type of files';
        elseif (length(sInputs) < All(i).nMinFiles)
            sProc.reason = sprintf('Needs at least %d files', All(i).nMinFiles);
        elseif ~IsSupported(All(i).options, sInputs(1).FileType)
            sProc.reason = 'Not available in the browser yet';
        end
        sProcs{end+1} = sProc; %#ok<AGROW>
    end
end


%% ===== IS SUPPORTED =====
% Some options are not available in the browser yet: all the types that DescribeOptions does not know
function res = IsSupported(options, FileType)
    TYPES = {'label', 'separator', 'text', 'textarea', 'value', 'range', 'timewindow', 'baseline', 'poststim', 'freqrange_static', ...
        'checkbox', 'radio', 'radio_line', 'radio_label', 'radio_linelabel', 'combobox', 'combobox_label', 'list_vertical', 'list_horizontal', ...
        'subjectname', 'channelname', 'filename', 'datafile', 'button'};
    res = true;
    if isempty(options)
        return;
    end
    for optName = fieldnames(options)'
        opt = options.(optName{1});
        if IsDisplayed(opt, FileType) && ~ismember(opt.Type, TYPES)
            res = false;
            return;
        end
    end
end

% Option that the form shows for this type of files
function res = IsDisplayed(opt, FileType)
    res = isfield(opt, 'Type') && ~(isfield(opt, 'Hidden') && isequal(opt.Hidden, 1)) && IsForType(opt, FileType);
end

function res = IsForType(opt, FileType)
    res = ~(isfield(opt, 'InputTypes') && iscell(opt.InputTypes) && ~any(strcmpi(FileType, opt.InputTypes)));
end


%% ===== NAMES: SUBJECTS, CHANNELS =====
% Text with a list of suggestions, as the editable lists of the desktop
function s = AddNames(s, names, value, firstChoice)
    s.kind    = 'names';
    s.choices = names(:)';
    if ~isempty(firstChoice)
        s.value = firstChoice;
    elseif ischar(value) && ~isempty(value)
        s.value = value;
    elseif ~isempty(names)
        s.value = names{1};
    else
        s.value = '';
    end
end

function names = GetSubjectNames()
    names = {};
    ProtocolSubjects = bst_get('ProtocolSubjects');
    if ~isempty(ProtocolSubjects) && ~isempty(ProtocolSubjects.Subject)
        names = {ProtocolSubjects.Subject.Name};
    end
    if isempty(names)
        names = {'NewSubject'};
    end
end

function names = GetChannelNames(sInputs)
    names = {};
    if ~isempty(sInputs(1).ChannelFile)
        ChannelMat = in_bst_channel(sInputs(1).ChannelFile, 'Channel');
        names = {ChannelMat.Channel.Name};
    end
end


%% ===== FILES =====
% Same as in panel_process_select.m: opt.Value = {FileNames, FileFormat, DialogType, WindowTitle, DefaultDir, SelectionMode, FilesOrDir, Filters, DefaultFormat}
function s = AddFile(s, opt, sInputs)
    s.kind  = 'file';
    Value   = opt.Value;
    Filters = {{'*'}, 'All files (*.*)', 'ALL'};
    path    = '';
    iFilter = 1;
    if (length(Value) == 9)
        Filters = Value{8};
        LastUsedDirs = bst_get('LastUsedDirs');
        if isfield(LastUsedDirs, Value{5})
            path = LastUsedDirs.(Value{5});
        else
            path = Value{5};
        end
        DefaultFormats = bst_get('DefaultFormats');
        if isfield(DefaultFormats, Value{9}) && ~isempty(DefaultFormats.(Value{9})) && (size(Filters, 2) == 3)
            iFilter = max([1, find(strcmpi(Filters(:,3), DefaultFormats.(Value{9})), 1)]);
        end
    else
        Value = [Value(1:min(2,end)), cell(1, 2 - min(2,length(Value))), {'open', 'Open file', '', 'single', 'files_and_dirs'}];
    end
    if isempty(path) || ~ischar(path)
        path = bst_get('UserDir');
    end
    target = Value{7};
    % Export: a folder for several files
    if strcmpi(s.name, 'exportcustomname') && (length(sInputs) > 1)
        target = 'dirs';
    end
    files = Value{1};
    if ischar(files) && ~isempty(files)
        files = {files};
    elseif ~iscell(files)
        files = {};
    end
    s.value  = struct('files', {files}, 'iFilter', iFilter);
    s.dialog = struct('title', Value{4}, 'isSave', strcmpi(Value{3}, 'save'), 'isMultiple', strcmpi(Value{6}, 'multiple'), ...
                      'target', target, 'path', path, 'filters', {Filters(:,2)'}, 'iFilter', iFilter);
end

function Value = ReadFile(v, opt)
    Value = opt.Value;
    files = v.files;
    if isempty(files)
        Value{1} = '';
        return;
    end
    files = cellstr(files);
    files = files(:)';
    isMultiple = (length(Value) >= 6) && strcmpi(Value{6}, 'multiple');
    if isMultiple
        Value{1} = files;
    else
        Value{1} = files{1};
    end
    if (length(Value) < 9)
        return;
    end
    Filters = Value{8};
    if (size(Filters, 2) == 3)
        FileFormat = Filters{double(v.iFilter), 3};
        [tmp, tmp, fExt] = bst_fileparts(files{1}); %#ok<ASGLU>
        if strcmpi(FileFormat, 'EEG-NEUROSCAN') && ismember(lower(fExt), {'.cnt', '.eeg', '.avg', '.dat'})
            FileFormat = ['EEG-NEUROSCAN-' upper(fExt(2:end))];
        end
        Value{2} = FileFormat;
        DefaultFormats = bst_get('DefaultFormats');
        if isfield(DefaultFormats, Value{9})
            DefaultFormats.(Value{9}) = Filters{double(v.iFilter), 3};
            bst_set('DefaultFormats', DefaultFormats);
        end
    end
    LastUsedDirs = bst_get('LastUsedDirs');
    if isfield(LastUsedDirs, Value{5})
        newDir = files{1};
        if ~isdir(newDir)
            newDir = bst_fileparts(newDir);
        end
        LastUsedDirs.(Value{5}) = newDir;
        bst_set('LastUsedDirs', LastUsedDirs);
    end
end


%% ===== GET PROCESS =====
% Same options as in panel_process_select.m: GetAvailableProcesses and AddProcess
function sProcess = GetProcess(ProcessName, sInputs, TimeVector)
    sProcess = panel_process_select('GetProcess', ProcessName);
    if isempty(sProcess)
        error(['Unknown process: ' ProcessName]);
    end
    FileType = sInputs(1).FileType;
    isFilter = any(strcmpi(sProcess.Category, {'Filter', 'Filter2'}));
    if isempty(sProcess.options)
        sProcess.options = struct();
    end
    % Absolute values of sources
    if strcmpi(FileType, 'results') && isFilter && ismember(sProcess.isSourceAbsolute, [0,1]) && ~isfield(sProcess.options, 'source_abs')
        sProcess.options.source_abs.Comment = ['<B>Use absolute values of source activations</B><BR>' ...
                                               'or the norm of the three orientations for unconstrained maps.'];
        sProcess.options.source_abs.Type    = 'checkbox';
        sProcess.options.source_abs.Value   = sProcess.isSourceAbsolute;
        sProcess.options.source_abs.Group   = 'input';
    end
    % Continuous files
    if strcmpi(FileType, 'raw') && isFilter && ismember(1, sProcess.processDim)
        sProcess.options.read_all.Comment = 'Process the entire file at once<BR><I>(select to process files with SSP, may require a lot of memory)</I>';
        sProcess.options.read_all.Type    = 'checkbox';
        sProcess.options.read_all.Value   = 0;
        sProcess.options.read_all.Group   = 'input';
    end
    % Remove the options for the other types of files
    for optName = fieldnames(sProcess.options)'
        if ~IsForType(sProcess.options.(optName{1}), FileType)
            sProcess.options = rmfield(sProcess.options, optName{1});
        end
    end
    % Values used the last time
    if ~isempty(fieldnames(sProcess.options))
        sProcess = panel_process_select('SetDefaultOptions', sProcess, TimeVector);
    end
end


%% ===== GET FORM =====
function sForm = GetForm(ProcessName, FileNames) %#ok<DEFNU>
    [sInputs, TimeVector] = GetInputs(FileNames);
    sProcess = GetProcess(ProcessName, sInputs, TimeVector);
    sForm.name    = ProcessName;
    sForm.comment = str_striptag(sProcess.Comment);
    sForm.help    = '';
    if ischar(sProcess.Description)
        sForm.help = sProcess.Description;
    end
    sForm.options = DescribeOptions(sProcess, TimeVector, sInputs);
end


%% ===== DESCRIBE OPTIONS =====
% Same controls as UpdateProcessOptions in panel_process_select.m
function sOpts = DescribeOptions(sProcess, TimeVector, sInputs)
    sOpts = {};
    % Subject selected in the database explorer
    sSubjectName = '';
    if ~isempty(sInputs(1).SubjectName)
        sSubjectName = sInputs(1).SubjectName;
    end
    for optName = fieldnames(sProcess.options)'
        opt = sProcess.options.(optName{1});
        if ~IsDisplayed(opt, sInputs(1).FileType)
            continue;
        end
        s = struct('name', optName{1}, 'kind', 'unsupported', 'group', 'process', 'comment', '', 'class', '', 'controller', []);
        if isfield(opt, 'Group') && ischar(opt.Group) && ismember(lower(opt.Group), {'input', 'output'})
            s.group = lower(opt.Group);
        end
        if isfield(opt, 'Comment') && ischar(opt.Comment)
            s.comment = opt.Comment;
        end
        if isfield(opt, 'Class') && ischar(opt.Class)
            s.class = opt.Class;
        end
        if isfield(opt, 'Controller') && ~isempty(opt.Controller)
            s.controller = opt.Controller;
        end
        switch (opt.Type)
            case 'label'
                s.kind = 'label';
            case 'separator'
                s.kind = 'separator';
            case {'text', 'textarea'}
                s.kind  = opt.Type;
                s.value = opt.Value;
                if ~ischar(s.value)
                    s.value = '';
                end
            case 'value'
                [units, precision] = GetUnits(opt, TimeVector);
                s.kind  = 'value';
                s.units = units;
                s.value = panel_time('FormatValue', opt.Value{1}, units, precision);
            case {'range', 'timewindow', 'baseline', 'poststim', 'freqrange_static'}
                if strcmpi(opt.Type, 'freqrange_static')
                    units = 'Hz';
                    precision = 3;
                else
                    [units, precision, bounds] = GetUnits(opt, TimeVector);
                end
                s.kind   = 'range';
                s.units  = units;
                s.hasAll = ismember(opt.Type, {'timewindow', 'baseline'});
                s.isAll  = false;
                value    = [];
                if iscell(opt.Value) && ~isempty(opt.Value) && ~isempty(opt.Value{1})
                    value = opt.Value{1};
                elseif s.hasAll
                    s.isAll = true;
                    value   = bounds;
                elseif strcmpi(opt.Type, 'freqrange_static')
                    value   = [0 100];
                end
                s.value = {'', ''};
                if (length(value) >= 2)
                    s.value = {panel_time('FormatValue', value(1), units, precision), panel_time('FormatValue', value(2), units, precision)};
                end
            case 'checkbox'
                s.kind  = 'checkbox';
                s.value = ~isempty(opt.Value) && logical(opt.Value(1));
            case 'radio'
                s = AddChoices(s, 'radio', opt.Comment, num2cell(1:length(opt.Comment)), opt.Value);
            case 'radio_line'
                s = AddChoices(s, 'radioline', opt.Comment(1:end-1), num2cell(1:length(opt.Comment)-1), opt.Value);
                s.comment = opt.Comment{end};
            case 'radio_label'
                s = AddChoices(s, 'radio', opt.Comment(1,:), opt.Comment(2,:), opt.Value);
            case 'radio_linelabel'
                s = AddChoices(s, 'radioline', opt.Comment(1,1:end-1), opt.Comment(2,1:end-1), opt.Value);
                s.comment = opt.Comment{1,end};
            case 'combobox'
                s = AddChoices(s, 'select', opt.Value{2}, num2cell(1:length(opt.Value{2})), opt.Value{1});
            case 'combobox_label'
                s = AddChoices(s, 'select', opt.Value{2}(1,:), opt.Value{2}(2,:), opt.Value{1});
            case {'list_vertical', 'list_horizontal'}
                s = AddChoices(s, 'list', opt.Comment(1:end-1), opt.Comment(1:end-1), []);
                s.comment = opt.Comment{end};
                s.value   = {};
                if iscell(opt.Value)
                    s.value = opt.Value(:)';
                end
            case 'subjectname'
                s = AddNames(s, GetSubjectNames(), opt.Value, sSubjectName);
            case 'channelname'
                s = AddNames(s, GetChannelNames(sInputs), opt.Value, '');
            case {'filename', 'datafile'}
                s = AddFile(s, opt, sInputs);
            case 'button'
                % Button that opens a window of the desktop: displayed, but not active
                s.kind    = 'button';
                s.comment = opt.Comment{2};
                s.value   = opt.Comment{3};
        end
        sOpts{end+1} = s; %#ok<AGROW>
    end
end

function s = AddChoices(s, kind, labels, values, value)
    s.kind    = kind;
    s.labels  = labels(:)';
    s.values  = values(:)';
    s.value   = value;
end


%% ===== GET UNITS =====
% Same rules as UpdateProcessOptions in panel_process_select.m, and gui_validate_text.m
function [units, precision, bounds, valFreq] = GetUnits(opt, TimeVector)
    units     = ' ';
    precision = [];
    if (length(opt.Value) >= 2) && ~isempty(opt.Value{2})
        units = opt.Value{2};
    end
    if (length(opt.Value) >= 3) && ~isempty(opt.Value{3})
        precision = opt.Value{3};
    end
    % Precision of the values
    if ismember(units, {'s', 'ms', 'time'})
        if (length(TimeVector) > 2)
            valFreq = 1 / (TimeVector(2) - TimeVector(1));
        else
            valFreq = 1000;
        end
    elseif ~isempty(precision)
        valFreq = 10 ^ precision;
    else
        valFreq = 100;
    end
    % Bounds
    if ismember(opt.Type, {'timewindow', 'baseline', 'poststim'})
        if (length(TimeVector) >= 2)
            bounds = [TimeVector(1), TimeVector(end)];
        else
            bounds = [0, 1];
        end
    elseif strcmpi(opt.Type, 'value') && strcmpi(units, 'Hz')
        bounds = [0, 100000];
    else
        bounds = [-1e30, 1e30];
    end
    if strcmpi(units, 'time')
        if (max(abs(bounds)) > 2)
            units = 's';
        else
            units = 'ms';
        end
    end
    % Number of digits
    if isempty(precision)
        dt = 1 / valFreq;
        if strcmpi(units, 'ms')
            dt = dt * 1000;
        end
        if (dt < 1)
            precision = ceil(-log10(dt));
        elseif (dt == 1)
            precision = 0;
        else
            precision = 1;
        end
    end
end


%% ===== READ NUMBER =====
% Text typed by the user => value in the units of Brainstorm
function val = ReadNumber(str, opt, units, bounds, valFreq, TimeVector)
    str = strtrim(char(str));
    val = [];
    % Only numbers: the text is never executed
    if ~isempty(str)
        if isempty(regexp(str, '^[\d\s.,;:eE+\-\[\]]*$', 'once'))
            error('"%s" is not a number.', str);
        end
        val = str2num(str); %#ok<ST2NM>
        if isempty(val)
            error('"%s" is not a number.', str);
        end
    elseif ~ismember(units, {'list', 'optional'})
        error('Enter a value for "%s".', str_striptag(opt.Comment));
    end
    if strcmpi(units, 'ms')
        val = val / 1000;
    end
    % Closest value that is available
    if ismember(opt.Type, {'timewindow', 'baseline', 'poststim'}) && (length(TimeVector) > 2)
        val = TimeVector(bst_closest(val(1), TimeVector));
    elseif ~isempty(val)
        val = bst_saturate(round(val * valFreq) / valFreq, bounds);
        if (length(val) > 1) && ~strcmpi(units, 'list')
            val = val(1);
        end
    end
end


%% ===== SET VALUES =====
% Values of the form => options of the process
function sProcess = SetValues(sProcess, sValues, TimeVector)
    ProcessOptions = bst_get('ProcessOptions');
    for optName = fieldnames(sProcess.options)'
        optName = optName{1}; %#ok<FXSET>
        opt = sProcess.options.(optName);
        if ~isfield(sValues, optName) || ~isfield(opt, 'Type') || (isfield(opt, 'Hidden') && isequal(opt.Hidden, 1))
            continue;
        end
        v = sValues.(optName);
        switch (opt.Type)
            case {'text', 'textarea'}
                value = char(v);
            case 'value'
                [units, precision, bounds, valFreq] = GetUnits(opt, TimeVector); %#ok<ASGLU>
                value    = opt.Value;
                value{1} = ReadNumber(v, opt, units, bounds, valFreq, TimeVector);
                value{2} = units;
            case {'range', 'timewindow', 'baseline', 'poststim', 'freqrange_static'}
                if strcmpi(opt.Type, 'freqrange_static')
                    units   = 'Hz';
                    bounds  = [0 10000];
                    valFreq = 1000;
                else
                    [units, precision, bounds, valFreq] = GetUnits(opt, TimeVector); %#ok<ASGLU>
                end
                value = opt.Value;
                if isempty(value)
                    value = cell(1, 3);
                end
                value{2} = units;
                if isfield(v, 'isAll') && v.isAll
                    value{1} = [];
                else
                    value{1} = [ReadNumber(v.start, opt, units, bounds, valFreq, TimeVector), ...
                                ReadNumber(v.stop,  opt, units, bounds, valFreq, TimeVector)];
                    if (length(value{1}) == 2) && (value{1}(1) > value{1}(2))
                        error('"%s": the first value must be smaller than the second one.', str_striptag(opt.Comment));
                    end
                end
            case 'checkbox'
                value = double(v);
            case {'subjectname', 'channelname'}
                value = char(v);
            case {'filename', 'datafile'}
                value = ReadFile(v, opt);
            case {'radio', 'radio_line'}
                value = double(v);
            case {'radio_label', 'radio_linelabel'}
                value = char(v);
            case 'combobox'
                value = {double(v), opt.Value{2}};
            case 'combobox_label'
                value = {char(v), opt.Value{2}};
            case {'list_vertical', 'list_horizontal'}
                if isempty(v)
                    value = {};
                else
                    value = cellstr(v);
                    value = value(:)';
                end
            otherwise
                continue;
        end
        sProcess.options.(optName).Value = value;
        % Remember this value for the next time
        ProcessOptions.SavedParam.([func2str(sProcess.Function), '__', optName]) = value;
    end
    bst_set('ProcessOptions', ProcessOptions);
    % Same as panel_process_select('GetPanelContents')
    if isfield(sProcess.options, 'source_abs')
        sProcess.isSourceAbsolute = sProcess.options.source_abs.Value;
    else
        sProcess.isSourceAbsolute = max(0, min(1, sProcess.isSourceAbsolute));
    end
end


%% ===== RUN =====
function result = Run(ProcessName, FileNames, sValues) %#ok<DEFNU>
    global GlobalData;
    if bst_get('ReadOnly')
        error('BstWeb:ReadOnly', 'This protocol is open in read-only mode: the results cannot be saved.');
    end
    [sInputs, TimeVector] = GetInputs(FileNames);
    sProcess = GetProcess(ProcessName, sInputs, TimeVector);
    sProcess = SetValues(sProcess, sValues, TimeVector);
    errMsg = panel_process_select('CheckProcessAdvancedOpts', sProcess);
    if ~isempty(errMsg)
        error('%s', errMsg);
    end
    % bst_process saves the report in a new file, and clears it
    oldReports = GetReportFiles();
    sOutputs = bst_process('Run', sProcess, sInputs, [], 1);
    bst_progress('stop');
    result.nOutputs = length(sOutputs);
    % Errors and warnings of the report
    result.errors   = {};
    result.warnings = {};
    Reports = GlobalData.ProcessReports.Reports;
    for ReportFile = setdiff(GetReportFiles(), oldReports)
        ReportMat = load(ReportFile{1}, 'Reports');
        Reports = [Reports; ReportMat.Reports]; %#ok<AGROW>
    end
    for i = 1:size(Reports, 1)
        if ~ismember(lower(Reports{i,1}), {'error', 'warning'})
            continue;
        end
        strMsg = Reports{i,4};
        if ~ischar(strMsg)
            continue;
        end
        if strcmpi(Reports{i,1}, 'error')
            result.errors{end+1} = bst_web('CleanMessage', strMsg);
        else
            result.warnings{end+1} = strMsg;
        end
    end
end

function files = GetReportFiles()
    reportsDir = bst_get('UserReportsDir');
    list  = dir(bst_fullfile(reportsDir, 'report_*.mat'));
    files = cellfun(@(c)bst_fullfile(reportsDir, c), {list.name}, 'UniformOutput', false);
end
