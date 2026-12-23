classdef BufferedImage < handle
% BUFFEREDIMAGE: Same as java.awt.image.BufferedImage when MATLAB runs without Java (web interface).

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

properties (Constant)
    TYPE_INT_RGB  = 1;
    TYPE_INT_ARGB = 2;
end
properties
    Pixels;     % [height x width], int32: alpha, red, green, blue
end
methods
    function this = BufferedImage(width, height, varargin)
        this.Pixels = zeros(double(height), double(width), 'int32');
    end
    function setRGB(this, x, y, width, height, values, offset, scanSize)
        values = reshape(values(offset + (1:scanSize*height)), scanSize, height)';
        this.Pixels(y + (1:height), x + (1:width)) = values(:, 1:width);
    end
    function n = getWidth(this)
        n = size(this.Pixels, 2);
    end
    function n = getHeight(this)
        n = size(this.Pixels, 1);
    end
    function img = getImage(this)
        pixels = typecast(this.Pixels(:), 'uint32');
        img = cat(3, bitand(bitshift(pixels, -16), 255), bitand(bitshift(pixels, -8), 255), bitand(pixels, 255));
        img = uint8(reshape(img, [size(this.Pixels), 3]));
    end
end
end
