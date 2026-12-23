function [output, info] = zmat(input, iscompress, method, varargin)
% ZMAT: Compression without Java, for the plugins JSONLab and JNIfTI.
%
% USAGE:  [output, info] = zmat(input, 1, method)   : Compress (method: 'zlib', 'gzip' or 'base64')
%                 output = zmat(input, 0, method)   : Decompress, returns uint8 values
%                 output = zmat(input, info)        : Decompress, with the type and the size of the initial array
%
% NOTE: These plugins use the ZMat toolbox (https://github.com/NeuroJSON/zmat) when Java is not available.
%       This function has the same interface, but supports only the methods that these plugins need.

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

if (nargin < 2) || isempty(iscompress)
    iscompress = 1;
end
if (nargin < 3) || isempty(method)
    method = 'zlib';
end
info = struct('type', class(input), 'size', size(input), 'byte', 1, 'method', method, 'status', 0, 'level', 1);
sInit = [];
if isstruct(iscompress)
    sInit = iscompress;
    method = sInit.method;
    iscompress = 0;
end
if ischar(input) || islogical(input)
    input = uint8(input);
end
if ~isa(input, 'uint8')
    input = typecast(input(:)', 'uint8');
end
input = input(:);

switch lower(method)
    case 'base64'
        if iscompress
            output = char(matlab.net.base64encode(input'));
        else
            output = matlab.net.base64decode(char(input(~isspace(char(input)))'));
        end
    case {'zlib', 'gzip'}
        isZlib = strcmpi(method, 'zlib');
        if iscompress
            output = Compress(input, isZlib)';
        elseif isZlib
            output = typecast(dunzip(input), 'uint8')';
        else
            output = RunFile(@gunzip, input, 'data.gz')';
        end
    otherwise
        error(['This compression method is not available in the web interface: ' method]);
end
% Initial array
if ~isempty(sInit) && isfield(sInit, 'type')
    if strcmp(sInit.type, 'char')
        output = char(output);
    elseif strcmp(sInit.type, 'logical')
        output = logical(output);
    else
        output = typecast(output, sInit.type);
    end
    output = reshape(output, sInit.size);
end
end


%% ===== COMPRESS =====
function Z = Compress(M, isZlib)
    Z = RunFile(@gzip, M, 'data');
    if ~isZlib
        return;
    end
    % GZIP header: 10 bytes, then optional fields
    flags  = Z(4);
    iStart = 11;
    if bitand(flags, 4)
        iStart = iStart + 2 + double(Z(iStart)) + 256 * double(Z(iStart + 1));
    end
    for mask = [8, 16]
        if bitand(flags, mask)
            iStart = iStart + find(Z(iStart:end) == 0, 1);
        end
    end
    if bitand(flags, 2)
        iStart = iStart + 2;
    end
    % Same compressed data with the header and the checksum of ZLIB
    Z = [uint8([120; 156]); Z(iStart:end-8); typecast(swapbytes(get_adler32(M)), 'uint8')'];
end

% Function of MATLAB that reads and writes files
function out = RunFile(fcn, in, fileName)
    tmpDir = tempname();
    mkdir(tmpDir);
    cleanup = onCleanup(@()rmdir(tmpDir, 's'));
    fid = fopen(fullfile(tmpDir, fileName), 'w');
    fwrite(fid, in, 'uint8');
    fclose(fid);
    files = fcn(fullfile(tmpDir, fileName), tmpDir);
    fid = fopen(files{1}, 'r');
    out = fread(fid, Inf, '*uint8');
    fclose(fid);
end
