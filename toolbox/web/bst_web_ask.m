function [res, isCancel, fileFilter] = bst_web_ask(msgType, msg, msgTitle, varargin)
% BST_WEB_ASK: Dialogs of java_dialog.m and java_getfile.m, in the web browser.
%
% USAGE:  [res, isCancel] = bst_web_ask(msgType, msg, msgTitle, ...)      : Same inputs and outputs as java_dialog.m
%         [fileList, fileFormat, fileFilter] = bst_web_ask('file', ...)               : Same inputs and outputs as java_getfile.m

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

% File selection
if strcmpi(msgType, 'file')
    [res, isCancel, fileFilter] = AskFile(msg, msgTitle, varargin{:});
    return;
end
fileFilter = [];
if (nargin < 3)
    msgTitle = '';
end
if (nargin < 2)
    msg = '';
end
msgType = lower(msgType);
isCancel = 0;

% ===== MESSAGES =====
% The text is displayed in the page, without waiting
if ismember(msgType, {'error', 'errorhelp', 'warning', 'msgbox'})
    levels = struct('error', 'error', 'errorhelp', 'error', 'warning', 'warning', 'msgbox', 'info');
    titles = struct('error', 'Error', 'errorhelp', 'Error', 'warning', 'Warning', 'msgbox', 'Information');
    if isempty(msgTitle)
        msgTitle = titles.(msgType);
    end
    if iscell(msg)
        msg = sprintf('%s\n', msg{:});
    end
    disp(['BST> ' msgTitle ': ' str_striptag(msg)]);
    bst_web('Send', 'message', struct('level', levels.(msgType), 'title', msgTitle, 'message', msg));
    res = 1;
    return;
end

% ===== QUESTIONS =====
sQuestion = struct('type', msgType, 'title', msgTitle);
% Always lists, also with only one element
if iscell(msg)
    sQuestion.message = '';
    sQuestion.labels  = msg(:)';
else
    sQuestion.message = msg;
    sQuestion.labels  = {msg};
end
opt = [varargin, cell(1, 2)];
switch (msgType)
    case 'confirm'
        sQuestion.buttons = {'Yes', 'No'};
        sQuestion.default = 'Yes';
    case 'question'
        if isempty(opt{1})
            opt{1} = {'Yes', 'No'};
        end
        if isempty(opt{2})
            opt{2} = opt{1}{1};
        end
        sQuestion.buttons = opt{1}(:)';
        sQuestion.default = opt{2};
        % bst_save.m: if nobody can answer, "Retry" would never stop
        if all(ismember({'Retry', 'Cancel'}, sQuestion.buttons))
            sQuestion.noAnswer = 'Cancel';
        end
    case 'input'
        if isempty(opt{1})
            values = repmat({''}, 1, length(sQuestion.labels));
        elseif iscell(opt{1})
            values = opt{1}(:)';
        else
            values = opt(1);
        end
        % The default values can be numbers
        for i = 1:length(values)
            if isnumeric(values{i})
                values{i} = num2str(values{i});
            end
        end
        sQuestion.values = values;
    case 'checkbox'
        sQuestion.choices = opt{1}(:)';
        if isempty(opt{2})
            sQuestion.selected = num2cell(false(1, length(opt{1})));
        else
            sQuestion.selected = num2cell(logical(opt{2}(:)'));
        end
    case 'radio'
        sQuestion.choices = opt{1}(:)';
        sQuestion.default = max([1, opt{2}]);
    case 'combo'
        sQuestion.choices = opt{1}(:)';
        sQuestion.default = opt{2};
    case {'color', 'hotkey'}
        % Nothing to add
    otherwise
        error(['Unknown type of question: ' msgType]);
end
answer = bst_web('Ask', sQuestion);

% ===== ANSWER =====
isCancel = isempty(answer);
res = [];
switch (msgType)
    case 'confirm'
        res = double(isequal(answer, 'Yes'));
    case {'question', 'combo', 'hotkey'}
        if ~isCancel
            res = char(answer);
        end
    case 'input'
        if ~isCancel
            values = ToCell(answer);
            if iscell(msg)
                res = values(:)';
            else
                res = values{1};
            end
        end
    case 'checkbox'
        if ~isCancel
            isSelected = logical(answer.selected(:)');
            if isempty(opt{2})
                res = opt{1}(isSelected);
            else
                res = double(isSelected);
            end
        end
    case {'radio', 'color'}
        if ~isCancel
            res = double(answer(:)');
        end
end
end


%% ===== ASK FILE =====
function [fileList, fileFormat, fileFilter] = AskFile(DialogType, WindowTitle, DefaultDir, SelectionMode, FilesOrDir, Filters, defaultFilter)
    fileList   = [];
    fileFormat = [];
    fileFilter = [];
    if isempty(DefaultDir)
        DefaultDir = bst_get('UserDir');
    end
    % The figures of the web browser cannot be saved as MATLAB figures
    if strcmpi(DialogType, 'save') && (size(Filters, 2) == 3)
        Filters(strcmp(Filters(:,3), 'FIG'), :) = [];
    end
    % Default filter: index, or name
    iFilter = 1;
    if isnumeric(defaultFilter) && ~isempty(defaultFilter)
        iFilter = defaultFilter;
    elseif ischar(defaultFilter) && (size(Filters, 2) == 3)
        iFilter = max([1, find(strcmpi(Filters(:,3), defaultFilter), 1)]);
    end
    % First suffix and name of each format: the page changes the name of the file with the format
    suffixes = cellfun(@(c)char(GetFirst(c)), Filters(:,1)', 'UniformOutput', 0);
    if (size(Filters, 2) == 3)
        formats = Filters(:,3)';
    else
        formats = repmat({''}, 1, size(Filters, 1));
    end
    sQuestion = struct(...
        'type',       'file', ...
        'title',      WindowTitle, ...
        'isSave',     strcmpi(DialogType, 'save'), ...
        'isMultiple', strcmpi(SelectionMode, 'multiple'), ...
        'target',     FilesOrDir, ...
        'path',       DefaultDir, ...
        'filters',    {Filters(:,2)'}, ...
        'suffixes',   {suffixes}, ...
        'formats',    {formats}, ...
        'iFilter',    iFilter);
    answer = bst_web('Ask', sQuestion);
    if isempty(answer)
        return;
    end
    fileList = ToCell(answer.files);
    if strcmpi(SelectionMode, 'single')
        fileList = fileList{1};
    end
    if (size(Filters, 2) == 3)
        fileFormat = Filters{answer.iFilter, 3};
    end
    fileFilter = org.brainstorm.file.BstFileFilter(Filters{answer.iFilter, :});
    % Save: add the extension, and confirm before replacing a file
    if sQuestion.isSave && ischar(fileList)
        suffix = Filters{answer.iFilter, 1};
        if ~iscell(suffix)
            suffix = {suffix};
        end
        [fPath, fBase, fExt] = bst_fileparts(fileList);
        % All the extensions of the format are valid (for example .nii and .gz)
        if (suffix{1}(1) == '.') && ~strcmp(suffix{1}, '.folder') && ~any(strcmpi(fExt, suffix))
            fileList = bst_fullfile(fPath, [fBase, suffix{1}]);
        end
        if file_exist(fileList) && ~isdir(fileList) && ~bst_web_ask('confirm', ['This file already exists: ' fileList 10 'Replace it?'], 'Save file')
            fileList   = [];
            fileFormat = [];
            fileFilter = [];
        end
    end
end


function c = GetFirst(c)
    if iscell(c)
        c = c{1};
    end
end


%% ===== LIST OF STRINGS =====
% jsondecode returns a char array for a list of strings that have the same length
function c = ToCell(x)
    if iscell(x)
        c = x(:)';
    elseif ischar(x)
        c = cellstr(x)';
    else
        c = {x};
    end
end
