function h = imshow(img, varargin)
% IMSHOW: Virtual function imshow(image): displays an image without axes, with square pixels.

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

hAxes = gca();
h = image(img, 'Parent', hAxes);
if (ndims(img) == 2)
    set(h, 'CDataMapping', 'scaled');
    set(ancestor(hAxes, 'figure'), 'Colormap', gray(256));
end
set(hAxes, 'YDir', 'reverse', 'XLim', [.5, size(img,2) + .5], 'YLim', [.5, size(img,1) + .5], 'DataAspectRatio', [1 1 1], 'Visible', 'off');
end
