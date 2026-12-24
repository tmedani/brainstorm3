function varargout = gui_layout(action, varargin)
% GUI_LAYOUT: Replaces toolbox/gui/gui_layout.m for the interface in a web browser.
%
% The page places the figures. The selected layout and the saved setups are the ones of the preferences of Brainstorm,
% created and applied by the original function.
%
% USAGE:  s = gui_layout('Get', [width, height])   : Selected layout, and the positions of the figures
%         gui_layout('LoadSetup', iSetup)          : Same functions as in toolbox/gui/gui_layout.m, then the page is updated
%         gui_layout('CreateNewSetup'), gui_layout('DeleteSetup', iSetup)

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
varargout = cell(1, nargout);
switch (action)
    case 'Update'
        % Called by bst_set('Layout', ...)
        bst_web('Send', 'layout', GetLayout([], false));
    case 'Get'
        varargout{1} = GetLayout(varargin{1}, false);
    case 'LoadSetup'
        manager = bst_get('Layout', 'WindowManager');
        Original('LoadSetup', varargin{:});
        % The page received the new figures before their positions
        bst_web_draw('Flush');
        if ~isequal(bst_get('Layout', 'WindowManager'), manager) || ~ismember(manager, {'TileWindows', 'WeightWindows', 'FullArea'})
            bst_web('Send', 'layout', GetLayout([], true));
        end
    case {'CreateNewSetup', 'DeleteSetup', 'GetFigureGroups'}
        [varargout{1:nargout}] = Original(action, varargin{:});
    case 'GetDecorationSize'
        varargout{1} = [0 0 0 0 0 0];
    case 'GetScreenClientArea'
        varargout{1} = GlobalData.Program.ScreenDef;
    case 'GetScreenBrainstormAreas'
        % [jBstArea, FigArea, nbScreens, jFigArea, jInsets]
        ScreenDef = GlobalData.Program.ScreenDef;
        out = {java.awt.Rectangle(0,0,0,0), ScreenDef(1).matlabPos, 1, ScreenDef(1).javaPos, ScreenDef(1).screenInsets};
        varargout = out(1:max(1,nargout));
    case 'PositionFigure'
        % (hFigure, figArea, decorationSize): keep the size only
        pos = get(varargin{1}, 'Position');
        set(varargin{1}, 'Position', [pos(1:2), varargin{2}(3:4)]);
end
end


% The original function: another file with the same name is before it in the path
function varargout = Original(varargin)
    persistent fcn;
    if isempty(fcn)
        oldDir = cd(fullfile(bst_get('BrainstormHomeDir'), 'toolbox', 'gui'));
        fcn = @gui_layout;
        cd(oldDir);
    end
    [varargout{1:nargout}] = fcn(varargin{:});
end


% OUTPUT: s.manager : 'TileWindows', 'WeightWindows', 'FullArea', 'None', or the name of a setup
%         s.isSetup : The positions replace the ones of the page
%         s.screen  : Height of the screen: the vertical positions are from its bottom
%         s.boxes   : {[handle, left, bottom, width, height]}, in pixels
%         s.weights : {[handle, x, y, width, height]} for the weighted layout: parts of the page, from the top
function s = GetLayout(deskSize, isSetup)
    global GlobalData;
    s = struct('manager', bst_get('Layout', 'WindowManager'), 'isSetup', isSetup, 'screen', GlobalData.Program.ScreenDef(1).matlabPos(4), 'boxes', {{}}, 'weights', {{}});
    if isempty(s.manager)
        s.manager = 'None';
    end
    for iDS = 1:length(GlobalData.DataSet)
        for iFig = 1:length(GlobalData.DataSet(iDS).Figure)
            hFig = GlobalData.DataSet(iDS).Figure(iFig).hFigure;
            if ishandle(hFig)
                s.boxes{end+1} = [hFig, get(hFig, 'Position')];
            end
        end
    end
    if strcmp(s.manager, 'WeightWindows') && ~isempty(deskSize)
        s.weights = GetWeights(deskSize);
    end
end


% Same rules as TileWindows(1) in toolbox/gui/gui_layout.m
function list = GetWeights(deskSize)
    list   = {};
    groups = Original('GetFigureGroups', 0);
    total  = sum([groups.VerticalWeight]);
    y      = 0;
    for iGroup = 1:length(groups)
        g      = groups(iGroup);
        height = g.VerticalWeight / total;
        others = [g.fDataTimeSeries, g.fTopography, g.f3DViz, g.fResultsTimeSeries, g.fTimefreq, g.fSpectrum, g.fConnect, g.fPac, g.fImage, g.fVideo, g.fOther, g.fMriViewer];
        n      = length(others);
        if (length(groups) == 1) && (n == 3)
            nCols = 2;
        elseif (deskSize(1) <= deskSize(2) * height)
            nCols = max(1, floor(sqrt(n)));
        else
            nCols = ceil(n / max(1, floor(sqrt(n))));
        end
        nRows = ceil(n / nCols);
        for i = 1:n
            iRow = floor((i-1) / nCols);
            list{end+1} = [others(i), mod(i-1, nCols) / nCols, y + height * iRow / nRows, 1 / nCols, height / nRows]; %#ok<AGROW>
        end
        % Continuous recordings: larger when they have more channels
        weights = ones(size(g.fRawViewer));
        if ~isempty(g.nRawChannels)
            part = g.nRawChannels / max([g.nRawChannels, 1]);
            weights(:)         = 7;
            weights(part < 1)  = 6;
            weights(part < .4) = 5;
            weights(part < .2) = 4;
            weights(part < .1) = 1;
        end
        yRaw = y;
        for i = 1:length(g.fRawViewer)
            hRaw = height * weights(i) / sum(weights);
            list{end+1} = [g.fRawViewer(i), 0, yRaw, 1, hRaw]; %#ok<AGROW>
            yRaw = yRaw + hRaw;
        end
        y = y + height;
    end
end
