function varargout = print(varargin)
% PRINT: Same as the function of MATLAB, for the figures of the interface in a web browser (see bst_web_object.m)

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

% Only the images: print(hFig, '-dpng', '-r300', FileName),  img = print(hFig, '-RGBImage')
isOption = cellfun(@(c)ischar(c) && ~isempty(c) && (c(1) == '-'), varargin);
options  = varargin(isOption);
args     = varargin(~isOption);
hFig = [];
fileName = '';
for i = 1:length(args)
    if ischar(args{i})
        fileName = args{i};
    else
        hFig = args{i};
    end
end
if isempty(hFig)
    hFig = gcf();
end
% Resolution in dots per inch: -r300. As on the screen: -r0, or no option
ratio = [];
for i = 1:length(options)
    if strncmpi(options{i}, '-r', 2) && ~strcmpi(options{i}, '-RGBImage')
        dpi = str2double(options{i}(3:end));
        if ~isfinite(dpi) || (dpi < 0)
            error('BstWeb:Picture', 'Resolution not understood: "%s"', options{i});
        elseif (dpi > 0)
            % 96 pixels per inch in the web browsers
            ratio = dpi / 96;
        end
    end
end
frame = getframe(hFig, [], ratio);
if any(strcmpi(options, '-RGBImage'))
    varargout{1} = frame.cdata;
    return;
end
formats = {'png', '.png'; 'jpeg', '.jpg'; 'tiff', '.tif'; 'tiffn', '.tif'; 'bmp', '.bmp'};
iFormat = 1;
for i = 1:length(options)
    if strncmpi(options{i}, '-d', 2)
        iFormat = find(strcmpi(regexprep(options{i}(3:end), '\d+$', ''), formats(:,1)), 1);
        if isempty(iFormat)
            error('BstWeb:Picture', 'The format "%s" is not available in the browser: use PNG, JPEG, TIFF or BMP.', options{i}(3:end));
        end
    end
end
[tmp__, tmp__, fExt] = fileparts(fileName); %#ok<ASGLU>
if isempty(fExt)
    fileName = [fileName, formats{iFormat, 2}];
end
imwrite(frame.cdata, fileName);
end
