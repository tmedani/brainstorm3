function h = msgbox(msg, wndTitle, varargin)
% MSGBOX: Message window in the browser.
%
% USAGE:  h = msgbox(msg, wndTitle, icon, mode)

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

if (nargin < 2)
    wndTitle = '';
end
icon = 'msgbox';
if ~isempty(varargin) && ischar(varargin{1}) && ismember(lower(varargin{1}), {'error', 'warn'})
    icons = struct('error', 'error', 'warn', 'warning');
    icon  = icons.(lower(varargin{1}));
end
if iscell(msg)
    msg = sprintf('%s\n', msg{:});
end
bst_web_ask(icon, msg, wndTitle);
% The functions wait for this figure or delete it: nothing to wait for
h = figure('Visible', 'off', 'Name', wndTitle);
delete(h);
end
