function hComp = bst_javacomponent(hParent, compType, compPos, compText, compIcon, compTooltip, compCallback, compTag, compSelected, fontSize)
% BST_JAVACOMPONENT: Replaces toolbox/gui/bst_javacomponent.m for the interface in a web browser.
%
% Same as the original function, but the browser receives the name of the icon and not its pixels.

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

if (nargin < 3) || isempty(compPos)
    compPos = [0, 0, .01, .01];
end
if (nargin < 4),  compText     = []; end
if (nargin < 5),  compIcon     = []; end
if (nargin < 6),  compTooltip  = []; end
if (nargin < 7),  compCallback = []; end
if (nargin < 8),  compTag      = []; end
if (nargin < 9) || isempty(compSelected), compSelected = 0; end
if (nargin < 10) || isempty(fontSize),    fontSize = 11;    end
% Background: same as the figure
if strcmpi(get(hParent, 'Type'), 'figure')
    bgColor = get(hParent, 'Color');
else
    bgColor = get(hParent, 'BackgroundColor');
end
% If the background is too dark, use a light grey
if (sum(bgColor) < 0.5)
    bgColor = [.8 .8 .8];
end
switch (compType)
    case 'label',  style = 'text';
    case 'text',   style = 'edit';
    case 'button', style = 'pushbutton';
    case 'toggle', style = 'togglebutton';
end
hComp = uicontrol(hParent, 'Style', style, 'Units', 'pixels', 'Position', compPos, 'BackgroundColor', bgColor);
if strcmp(compType, 'toggle') && compSelected
    set(hComp, 'Value', 1);
end
if ~isempty(compIcon) && isa(compIcon, 'javax.swing.ImageIcon')
    [tmp, iconName] = fileparts(compIcon.FileName); %#ok<ASGLU>
    set(hComp, 'Icon', iconName);
end
if ~isempty(compText)
    set(hComp, 'String', compText, 'FontUnits', 'pixels', 'FontSize', fontSize, 'FontWeight', 'bold');
end
if ~isempty(compTooltip)
    set(hComp, 'Tooltip', compTooltip);
end
if ~isempty(compCallback)
    set(hComp, 'Callback', compCallback);
end
if ~isempty(compTag)
    set(hComp, 'Tag', compTag);
end
end
