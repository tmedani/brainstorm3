function drawnow(varargin)
% DRAWNOW: Same as the function of MATLAB, for the graphics objects of the interface in a web browser (see bst_web_object.m)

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

% The events of MATLAB itself: the functions for the videos and the connections wait for them (VideoWriter, tcpclient)
builtin('drawnow', varargin{:});
% The browser receives the last changes.
% drawnow is called very often: the search in the path of MATLAB is done only once
persistent isFlush;
if isempty(isFlush)
    isFlush = (exist('bst_web_flush', 'file') > 0);
end
if isFlush && bst_isweb()
    bst_web_flush();
end
