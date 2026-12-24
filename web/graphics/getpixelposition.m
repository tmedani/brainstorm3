function pos = getpixelposition(h, isRecursive)
% GETPIXELPOSITION: Position in pixels of an object of the web interface, as in MATLAB
%
% USAGE:  pos = getpixelposition(h)          : In the parent
%         pos = getpixelposition(h, true)    : In the figure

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

obj = bst_web_handles(h);
if strcmp(obj.Type, 'figure')
    pos = bst_web_getprop(obj, 'position');
    if ~strcmp(obj.P.units, 'pixels')
        pos = bst_web_units(pos, obj.P.units, 'pixels', bst_web_getprop(bst_web_handles(0), 'screensize'), 12);
    end
    return;
end
pos = bst_web_axes('Pixels', obj);
objParent = bst_web_handles(obj.Parent);
if ((nargin < 2) || ~isRecursive) && ~strcmp(objParent.Type, 'figure')
    parentPos = bst_web_axes('Pixels', objParent);
    pos(1:2)  = pos(1:2) - parentPos(1:2) + 1;
end
end
