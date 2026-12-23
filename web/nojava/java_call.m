function res = java_call(obj, objMethod, methodProto, varargin)
% JAVA_CALL: Replaces toolbox/gui/java_call.m when MATLAB runs without Java (web interface).
%
% USAGE:  res = java_call(obj, objMethod)
%         res = java_call(obj, objMethod, methodProto, varargin)
%
% INPUT:
%    - obj         : Object of web/nojava, or name of the class for the static methods
%    - objMethod   : Name of the method
%    - methodProto : Not used here (types of the parameters)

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

if ischar(obj)
    obj = [obj '.' objMethod];
    if (nargout == 0)
        feval(obj, varargin{:});
    else
        res = feval(obj, varargin{:});
    end
elseif (nargout == 0)
    obj.(objMethod)(varargin{:});
else
    res = obj.(objMethod)(varargin{:});
end
