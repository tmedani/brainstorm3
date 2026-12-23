function saveas(hFig, fileName, format)
% SAVEAS: Same as the function of MATLAB, for the figures of the interface in a web browser (see bst_web_object.m)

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

[tmp__, tmp__, fExt] = fileparts(fileName); %#ok<ASGLU>
if (nargin < 3) || isempty(format)
    format = strrep(fExt, '.', '');
end
if ismember(lower(format), {'fig', 'm', 'mfig'})
    error('BstWeb:Picture', 'The Matlab figures (*.fig) cannot be saved from the browser: select an image format.');
end
print(hFig, ['-d', strrep(lower(format), 'jpg', 'jpeg')], fileName);
end
