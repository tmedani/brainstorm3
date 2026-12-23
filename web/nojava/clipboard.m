function varargout = clipboard(action, data)
% CLIPBOARD: Copy a text, for Brainstorm in a web browser: the page writes it in the clipboard.
%
% USAGE:  clipboard('copy', data)
%
% This folder is in the path only for the web interface: on the desktop, this is the function of MATLAB.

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

if strcmpi(action, 'copy')
    if ~ischar(data)
        data = mat2str(data);
    end
    bst_web('Send', 'clipboard', struct('text', data));
else
    bst_web('NotAvailable', 'Paste');
    varargout = {''};
end
end
