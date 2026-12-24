function out_figure_plotly(hFig) %#ok<INUSD>
% OUT_FIGURE_PLOTLY: Replaces the function of Brainstorm in the web interface
%
% The library of Plotly reads the figures of MATLAB, and does not know the figures of the web interface.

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

java_dialog('warning', ['The export to Plotly is only available in the desktop version.' 10 10 ...
    'In the browser, use the other items of the menu Snapshots:' 10 ...
    'Save as image, Export to file, Export to Matlab.'], 'Export to Plotly');
end
