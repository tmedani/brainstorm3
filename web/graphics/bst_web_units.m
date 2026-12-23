function pos = bst_web_units(pos, unitsOld, unitsNew, parentPos, charHeight)
% BST_WEB_UNITS: Convert a position [x y width height] to other units.
%
% INPUT:
%    - parentPos  : [x y width height] of the parent, in pixels
%    - charHeight : Height of one character, in pixels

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

if strcmp(unitsOld, unitsNew)
    return;
end
% Convert to pixels
switch (unitsOld)
    case 'pixels'
    case 'normalized'
        pos(1:2:end) = pos(1:2:end) * parentPos(3);
        pos(2:2:end) = pos(2:2:end) * parentPos(4);
        pos(1:2) = pos(1:2) + 1;
    otherwise
        [sx, sy] = GetScale(unitsOld, charHeight);
        pos(1:2:end) = pos(1:2:end) * sx;
        pos(2:2:end) = pos(2:2:end) * sy;
        pos(1:2) = pos(1:2) + 1;
end
% Convert to the new units
switch (unitsNew)
    case 'pixels'
    case 'normalized'
        pos(1:2) = pos(1:2) - 1;
        pos(1:2:end) = pos(1:2:end) / parentPos(3);
        pos(2:2:end) = pos(2:2:end) / parentPos(4);
    otherwise
        [sx, sy] = GetScale(unitsNew, charHeight);
        pos(1:2) = pos(1:2) - 1;
        pos(1:2:end) = pos(1:2:end) / sx;
        pos(2:2:end) = pos(2:2:end) / sy;
end
end

% Number of pixels: 96 pixels per inch
function [sx, sy] = GetScale(units, charHeight)
    switch (units)
        case 'points',       sx = 96/72;
        case 'inches',       sx = 96;
        case 'centimeters',  sx = 96/2.54;
        case 'characters'
            sx = charHeight * .55;
            sy = charHeight * 1.3;
            return;
        otherwise
            error(['Unknown units: ' units]);
    end
    sy = sx;
end
