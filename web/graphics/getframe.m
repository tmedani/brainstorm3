function [frame, map] = getframe(h, rect, ratio)
% GETFRAME: Same as the function of MATLAB, for the figures of the interface in a web browser (see bst_web_object.m)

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

if (nargin < 1) || isempty(h)
    h = gca();
end
hFig = ancestor(h, 'figure');
if isempty(hFig)
    error('BstWeb:Picture', 'This figure does not exist.');
end
% No web browser (tests): empty picture
figPos = get(hFig, 'Position');
if isempty(bst_web('Connection'))
    frame = struct('cdata', 255 * ones([figPos(4:-1:3), 3], 'uint8'), 'colormap', []);
    map   = [];
    return;
end
% The page draws the picture
bst_web_draw('Flush');
sQuestion = struct('type', 'picture', 'figure', hFig);
% Pixels of the picture for each pixel of the figure. Default: same as the screen
if (nargin >= 3) && ~isempty(ratio)
    sQuestion.ratio = ratio;
end
answer = bst_web('Ask', sQuestion);
if isstruct(answer)
    error('BstWeb:Picture', 'The web browser could not make the picture: %s', answer.error);
elseif isempty(answer)
    error('BstWeb:Picture', 'The web browser did not send the picture.');
end
tmpFile = [tempname, '.png'];
cleanup = onCleanup(@()delete(tmpFile));
fid = fopen(tmpFile, 'w');
fwrite(fid, matlab.net.base64decode(answer), 'uint8');
fclose(fid);
img = imread(tmpFile);
% Part of the figure
if (nargin < 2) || isempty(rect)
    rect = [];
    if (h ~= hFig)
        rect = bst_web_axes('Pixels', bst_web_handles(h));
    end
elseif (h ~= hFig)
    box = bst_web_axes('Pixels', bst_web_handles(h));
    rect(1:2) = rect(1:2) + box(1:2);
end
if ~isempty(rect)
    ratio = size(img, 2) / figPos(3);
    x = max(1, round(rect(1) * ratio)) : min(size(img, 2), round((rect(1) + rect(3)) * ratio));
    y = max(1, round((figPos(4) - rect(2) - rect(4)) * ratio)) : min(size(img, 1), round((figPos(4) - rect(2)) * ratio));
    img = img(y, x, :);
end
frame = struct('cdata', img, 'colormap', []);
if (nargout > 1)
    map   = [];
    frame = frame.cdata;
end
end
