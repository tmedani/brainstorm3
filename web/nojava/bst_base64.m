function y = bst_base64(action, x)
% BST_BASE64: Same as toolbox/misc/bst_base64.m, without Java (web interface).
%
% USAGE:  y = bst_base64('encode', x)   : Numbers (int8 or uint8) or text => text
%         y = bst_base64('decode', x)   : Text => column of int8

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

switch lower(action)
    case 'encode'
        if isa(x, 'int8')
            x = typecast(x(:), 'uint8');
        end
        y = matlab.net.base64encode(uint8(x(:)'));
    case 'decode'
        x = char(x);
        y = typecast(matlab.net.base64decode(x(~isspace(x))), 'int8');
        y = y(:);
    otherwise
        error(['Unsupported action: ' action]);
end
end
