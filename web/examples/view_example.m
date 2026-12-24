function varargout = view_example(varargin)
% VIEW_EXAMPLE: Example of a new figure for the developers, explained in web/DEVELOP.md
%
% It uses only the graphics of Matlab and functions of Brainstorm. The same code runs in the web interface and in the Java interface.
% It reads imported recordings. For a continuous file (link to raw file), use in_bst_data() and in_bst().
%
% USAGE:  hFig = view_example(DataFile, s)      : Plots some channels. s: see GetPanelContents() in panel_example.m
%            s = view_example('GetOptions')     : Options of the window panel_example_options.m
%                view_example('SetOptions', s)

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

persistent Options;
if isempty(Options)
    Options = struct('isGrid', 0, 'TimeUnit', 'ms');
end
if strcmp(varargin{1}, 'GetOptions')
    varargout{1} = Options;
elseif strcmp(varargin{1}, 'SetOptions')
    Options = varargin{2};
else
    varargout{1} = Plot(varargin{:}, Options);
end
end


%% ===== PLOT =====
function hFig = Plot(DataFile, s, Options)
    % Read the files
    bst_progress('start', 'Example', 'Reading the recordings...');
    DataMat    = in_bst_data(DataFile, 'F', 'Time');
    ChannelMat = in_bst_channel(bst_get('ChannelFileForStudy', DataFile), 'Channel');
    [tmp, iChannels] = ismember(s.Channels, {ChannelMat.Channel.Name}); %#ok<ASGLU>
    F = double(DataMat.F(iChannels, :)) * s.Gain * 1e6;
    if s.isAbs
        F = abs(F);
    end
    if s.isMean
        F = mean(F, 1);
    end
    factor = 1;
    if strcmp(Options.TimeUnit, 'ms')
        factor = 1000;
    end
    % Create the figure
    hFig  = figure('Name', s.Title, 'NumberTitle', 'off', 'Color', [1 1 1], 'Tag', 'FigExample');
    hAxes = axes('Parent', hFig);
    hLines = plot(hAxes, DataMat.Time * factor, F', 'LineWidth', s.LineWidth);
    if (s.iColor > 1)
        colors = {[0 0 0], [0 0 1]};
        set(hLines, 'Color', colors{s.iColor - 1});
    end
    % After plot(), which resets the properties of the axes
    set(hAxes, 'Tag', 'AxesExample');
    title(hAxes, s.Title);
    xlabel(hAxes, ['Time (' Options.TimeUnit ')']);
    ylabel(hAxes, '\muV');
    SetGrid(hAxes, Options.isGrid);
    % Actions of the user
    set([hFig; hAxes; hLines(:)], 'ButtonDownFcn', @(h,ev)bst_call(@Click, hFig, hAxes, factor));
    set(hFig, 'KeyPressFcn', @(h,ev)bst_call(@KeyPress, hAxes, ev));
    bst_progress('stop');
end


%% ===== MOUSE =====
function Click(hFig, hAxes, factor)
    import org.brainstorm.icon.*;
    % Right-click: menu
    if strcmp(get(hFig, 'SelectionType'), 'alt')
        jPopup = java_create('javax.swing.JPopupMenu');
        jCheck = gui_component('CheckBoxMenuItem', jPopup, [], 'Grid', [], [], @(h,ev)SetGrid(hAxes, ~IsGrid(hAxes)));
        jCheck.setSelected(IsGrid(hAxes));
        % Displays the key next to the item
        jCheck.setAccelerator(javax.swing.KeyStroke.getKeyStroke(java.awt.event.KeyEvent.VK_G, 0));
        jPopup.addSeparator();
        gui_component('MenuItem', jPopup, [], 'Save as image', IconLoader.ICON_SAVE, [], @(h,ev)bst_call(@out_figure_image, hFig));
        gui_popup(jPopup, hFig);
    % Click: changes the current time in all the figures of Brainstorm
    else
        point = get(hAxes, 'CurrentPoint');
        panel_time('SetCurrentTime', point(1,1) / factor);
    end
end


%% ===== KEYBOARD =====
function KeyPress(hAxes, ev)
    switch (ev.Key)
        case 'g'
            SetGrid(hAxes, ~IsGrid(hAxes));
    end
end


%% ===== GRID =====
function isGrid = IsGrid(hAxes)
    isGrid = strcmp(get(hAxes, 'XGrid'), 'on');
end
function SetGrid(hAxes, isGrid)
    values = {'off', 'on'};
    set(hAxes, 'XGrid', values{isGrid + 1}, 'YGrid', values{isGrid + 1});
end
