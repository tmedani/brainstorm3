function varargout = bst_web_mode(name, varargin)
% BST_WEB_MODE: Mouse modes of the figures: pan, rotate3d, datacursormode
%
% USAGE:         bst_web_mode(name)               : Switch on or off, current figure
%                bst_web_mode(name, 'on'/'off')
%                bst_web_mode(name, h, 'on'/'off') : h is a figure or an axes
%         hMode = bst_web_mode(name)
%         hMode = bst_web_mode(name, h)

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

args = varargin;
h = [];
if ~isempty(args) && ~ischar(args{1})
    h = args{1};
    args(1) = [];
end
if isempty(h)
    h = gcf();
end
hFig = ancestor(h(1), 'figure');
key  = ['WebMode_' name];
if ~isappdata(hFig, key)
    setappdata(hFig, key, bst_web_modeobj(hFig));
end
hMode = getappdata(hFig, key);
if ~isempty(args)
    % pan('xon'): only one direction
    switch lower(args{1})
        case {'on', 'off'},  hMode.Enable = lower(args{1});
        case 'xon',          hMode.Enable = 'on';  hMode.Motion = 'horizontal';
        case 'yon',          hMode.Enable = 'on';  hMode.Motion = 'vertical';
        case 'toggle',       hMode.Enable = Toggle(hMode.Enable);
    end
elseif (nargout == 0)
    hMode.Enable = Toggle(hMode.Enable);
end
if (nargout > 0)
    varargout{1} = hMode;
end
end

function value = Toggle(value)
    if strcmp(value, 'on')
        value = 'off';
    else
        value = 'on';
    end
end
