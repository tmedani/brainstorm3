function isOn = ishold(h)
% ISHOLD: Hold state of the axes of the web interface, as in MATLAB. Without any figure: false, and no figure is created
%
% USAGE:  isOn = ishold()
%         isOn = ishold(hAxes)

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

if (nargin < 1)
    h = get(0, 'CurrentFigure');
    if ~isempty(h)
        h = get(h, 'CurrentAxes');
    end
end
isOn = ~isempty(h) && strcmp(get(h, 'NextPlot'), 'add') && strcmp(get(ancestor(h, 'figure'), 'NextPlot'), 'add');
end
