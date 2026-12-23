function edit(fileName)
% EDIT: Replaces the editor of MATLAB, that needs a window: the text of the file is displayed in the web browser.
%
% USAGE:  edit(fileName)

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

if (nargin < 1) || (exist(fileName, 'file') ~= 2)
    error('Not available in the web interface: open this file with the editor of your computer.');
end
[tmp, fBase, fExt] = fileparts(fileName);
% Name of a function
if isempty(fExt)
    fileName = which(fileName);
    fExt = '.m';
end
view_text(fileName, [fBase, fExt], 1);
end
