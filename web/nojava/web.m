function varargout = web(url, varargin)
% WEB: Open a link, for Brainstorm in a web browser: the page opens the link.
%
% USAGE:  web(url, '-browser')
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

if (nargin < 1) || isempty(regexp(url, '^https?://', 'once'))
    bst_web('NotAvailable', 'This link');
else
    bst_web('Send', 'link', struct('url', url));
end
% status = 0: the page was opened
if (nargout >= 1)
    varargout = {0, [], url};
    varargout = varargout(1:nargout);
end
