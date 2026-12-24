function bst_web_newplot(hAxes, type)
% BST_WEB_NEWPLOT: Prepare the axes for a plot function, and set the same properties as MATLAB.
%
% USAGE:  bst_web_newplot(hAxes, '2D')     : plot, bar, histogram, fill
%         bst_web_newplot(hAxes, 'image')  : image, imagesc
%         bst_web_newplot(hAxes, '3D')     : plot3
%         bst_web_newplot(hAxes, 'surf')   : surf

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

nextPlot = get(hAxes, 'NextPlot');
newplot(hAxes);
isReplace = strcmpi(nextPlot, 'replace');
switch (type)
    case '2D'
        if isReplace
            set(hAxes, 'Box', 'on');
        end
    case 'image'
        if isReplace
            set(hAxes, 'Box', 'on', 'Layer', 'top');
        end
    case {'3D', 'surf'}
        if ~strcmpi(nextPlot, 'add')
            set(hAxes, 'View', [-37.5 30]);
        end
        if isReplace && strcmp(type, 'surf')
            set(hAxes, 'XGrid', 'on', 'YGrid', 'on', 'ZGrid', 'on');
        end
end
end
