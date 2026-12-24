function h = surf(varargin)
% SURF: Same as the function of MATLAB, for the graphics objects of the interface in a web browser (see bst_web_object.m)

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

args  = varargin;
names = {'xdata', 'ydata', 'zdata', 'cdata'};
nData = find(cellfun(@(c)ischar(c) || isstruct(c), [args, {''}]), 1) - 1;
% surf(Z): new plot, the previous content is deleted. surf('ZData', Z): the surface is added
if (nData > 0)
    nArgs = length(args);
    [hAxes, args] = bst_web_axesarg(args);
    % surf(Z), surf(Z, C), surf(X, Y, Z), surf(X, Y, Z, C), with or without the axes before
    if (nData - (nArgs - length(args)) <= 2)
        names = {'zdata', 'cdata'};
    end
    iParent = find(cellfun(@(c)ischar(c) && strcmpi(c, 'parent'), args), 1);
    if ~isempty(iParent)
        hAxes = args{iParent + 1};
        args(iParent + (0:1)) = [];
    end
    bst_web_newplot(hAxes, 'surf');
    args = [{hAxes}, args];
end
h = bst_web_primitive('surface', args, names);
obj = bst_web_handles(h);
if isempty(obj.P.cdata)
    set(h, 'CData', obj.P.zdata);
end
if isempty(obj.P.xdata)
    set(h, 'XData', 1:size(obj.P.zdata, 2), 'YData', (1:size(obj.P.zdata, 1))');
end
