function [result, bin] = bst_web_commands(commandName, p)
% BST_WEB_COMMANDS: Commands that the browser can call.
%
% USAGE:  [result, bin] = bst_web_commands(commandName, params)
%
% INPUT:
%    - commandName : One of the commands of web/contract/commands.json
%    - params      : Structure, parameters of the command
%
% OUTPUT:
%    - result : Structure or cell array, sent in JSON
%    - bin    : Cell array of uint8 vectors: values of the large arrays, see bst_web('AddArray')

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

result = struct();
bin    = {};
switch (commandName)
    % ===== SESSION =====
    case 'session.info'
        result.version    = bst_get('Version');
        result.matlab     = version('-release');
        result.isJava     = logical(bst_hasjava());
        result.isFlipY    = logical(bst_get('FlipYAxis'));
        result.isZeroLine = logical(bst_get('ShowZeroLines'));
        result.displayMode = bst_get('TSDisplayMode');
        result.isUniform  = logical(bst_get('UniformizeTimeSeriesScales'));
        result.link       = bst_web_link('GetState');
        result.figures    = bst_web_figure('GetAll');
    case 'memory.unload'
        bst_memory('UnloadAll', 'Forced');
        bst_web_figure('CloseAll');

    % ===== DATABASE EXPLORER =====
    case 'tree.get'
        result = bst_web_tree('Get');
    case 'tree.expand'
        bst_web_tree('Expand', p.id);
    case 'tree.click'
        bst_web_tree('Click', p.id);
    case 'tree.open'
        bst_web_tree('Open', p.id);
    case 'tree.rename'
        bst_web_tree('Rename', p.id, p.name);
    case 'tree.delete'
        bst_web_tree('Delete', ToCell(p.ids));
    case 'tree.copy'
        bst_web_tree('Copy', ToCell(p.ids), 0);
    case 'tree.cut'
        bst_web_tree('Copy', ToCell(p.ids), 1);
    case 'tree.paste'
        bst_web_tree('Paste', ToCell(p.ids));
    case 'tree.refresh'
        panel_protocols('UpdateTree');
    case 'tree.mode'
        bst_web_tree('SetMode', p.mode);
    case 'protocol.select'
        bst_web_tree('SetProtocol', p.iProtocol);

    % ===== MENUS =====
    case 'menu.tree'
        result.items = bst_web_menu('Tree', ToCell(p.ids));
    case 'menu.main'
        result.items = bst_web_menu('Main', p.name);
    case 'menu.open'
        result.items = bst_web_menu('Open', p.id);
    case 'menu.run'
        value = [];
        if isfield(p, 'value')
            value = p.value;
        end
        bst_web_menu('Run', p.id, value);

    % ===== FIGURES =====
    case 'figure.timeseries'
        [result, bin] = bst_web_figure('GetTimeseries', p.id);
    case 'figure.map'
        [result, bin] = bst_web_figure('GetMap', p.id, p.first, p.last);
    case 'figure.page'
        result = bst_web_figure('SetPage', p.id, p.start);
    case 'figure.close'
        bst_web_figure('Close', p.id);
    case 'surface.get'
        [result, bin] = bst_web_figure('GetSurface', p.file);
    case 'surface.smooth'
        [result, bin] = bst_web_figure('GetSmooth', p.file, p.smooth);
    case 'colormap.get'
        [result, bin] = bst_web_figure('GetColormap', p.type);
    case 'figure.options'
        bst_web_link('SetOptions', p.id, p.options);
    case 'figure.uniform'
        bst_set('UniformizeTimeSeriesScales', double(p.isUniform));
    case 'time.set'
        % Used by the functions that work on the current time
        panel_time('SetCurrentTime', p.time);

    % ===== LINKS BETWEEN THE FIGURES =====
    case 'channels.select'
        bst_web_link('SetSelectedRows', ToCell(p.names));
    case 'channels.view'
        bst_web_link('ViewSelected', p.id, ToCell(p.names));
    case 'channels.flag'
        bst_web_link('SetBad', p.id, ToCell(p.names), p.mode);
    case 'figure.related'
        bst_web_link('ViewRelated', p.id, p.target);
    case 'figure.navigate'
        bst_web_link('Navigate', p.id, p.action);

    % ===== PROCESSES =====
    case 'process.files'
        result = bst_web_process('GetFiles', ToCell(p.ids));
    case 'process.list'
        result.processes = bst_web_process('GetList', ToCell(p.files));
    case 'process.form'
        result = bst_web_process('GetForm', p.process, ToCell(p.files));
    case 'process.run'
        result = bst_web_process('Run', p.process, ToCell(p.files), p.options);
    otherwise
        error('BstWeb:UnknownCommand', ['Unknown command: ' commandName]);
end
end


%% ===== LIST OF STRINGS =====
% jsondecode returns [] for an empty list, and a char array for a list of strings that have the same length
function c = ToCell(x)
    if iscell(x)
        c = x(:)';
    elseif isempty(x)
        c = {};
    else
        c = cellstr(x)';
    end
end
