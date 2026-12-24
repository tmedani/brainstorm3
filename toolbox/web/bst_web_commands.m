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
%    - bin    : Cell array of uint8 vectors: values of the large arrays, see bst_web_draw('AddArray')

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
        result.layout     = gui_layout('Get', []);
    case 'memory.unload'
        bst_memory('UnloadAll', 'Forced');

    % ===== DATABASE EXPLORER =====
    case 'tree.get'
        result = bst_web_tree('Get');
    case 'tree.expand'
        bst_web_tree('Expand', p.id);
    case 'tree.click'
        if ~isfield(p, 'page') || ~isvarname(p.page)
            p.page = 'page';
        end
        bst_web_tree('Click', p.id, p.time, p.page);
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
    case 'tree.move'
        bst_web_tree('Move', ToCell(p.ids), p.id);
    case 'tree.refresh'
        panel_protocols('UpdateTree');
    case 'tree.mode'
        bst_web_tree('SetMode', p.mode);
    case 'tree.search'
        bst_web_tree('Search', p.action, double(p.index));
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

    % ===== FIGURES AND PANELS OF BRAINSTORM =====
    case 'draw.get'
        [result, bin] = bst_web_draw('GetAll');
    case 'layout.get'
        result = gui_layout('Get', [p.width, p.height]);
    case 'draw.event'
        bst_web_draw('Event', p);
    case 'panel.event'
        bst_web_panel('Event', p);
    case 'panel.menu'
        result.items = bst_web_panel('Menu', p.id);
    case 'panel.tabs'
        bst_web_main('ShowTabMenu');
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
