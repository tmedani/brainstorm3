function M = dunzip(Z)
% DUNZIP: Same as external/other/dunzip.m, without Java (web interface).
%
% USAGE:  M = dunzip(Z)
%
% INPUT:
%     - Z : ZLIB stream, vector of int8 or uint8
% OUTPUT:
%     - M : Column of int8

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

if isa(Z, 'int8')
    Z = typecast(Z(:), 'uint8');
end
Z = Z(:);
% ZLIB: header of 2 bytes, compressed data, checksum of 4 bytes
if (length(Z) < 6) || (bitand(Z(1), 15) ~= 8) || (mod(double(Z(1)) * 256 + double(Z(2)), 31) ~= 0) || bitand(Z(2), 32)
    error('The data are not in the ZLIB format.');
end
% The compressed data are the same in a GZIP file, only the header and the checksum are different.
% gunzip.m does not use this checksum: test here the one of the ZLIB format.
tmpDir = tempname();
mkdir(tmpDir);
cleanup = onCleanup(@()rmdir(tmpDir, 's'));
fid = fopen(fullfile(tmpDir, 'data.gz'), 'w');
fwrite(fid, [uint8([31 139 8 0 0 0 0 0 0 255])'; Z(3:end-4); zeros(8, 1, 'uint8')], 'uint8');
fclose(fid);
files = gunzip(fullfile(tmpDir, 'data.gz'), tmpDir);
fid = fopen(files{1}, 'r');
M = fread(fid, Inf, '*uint8');
fclose(fid);
if ~isequal(GetAdler32(M), swapbytes(typecast(Z(end-3:end), 'uint32')))
    error('The compressed data are damaged.');
end
M = typecast(M, 'int8');
end


%% ===== CHECKSUM =====
function value = GetAdler32(M)
    a = 1;
    b = 0;
    BLOCK = 1e6;
    for i = 1:BLOCK:length(M)
        x = double(M(i:min(i + BLOCK - 1, length(M))));
        n = length(x);
        b = mod(b + n * a + (n:-1:1) * x, 65521);
        a = mod(a + sum(x), 65521);
    end
    value = uint32(b * 65536 + a);
end
