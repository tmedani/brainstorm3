function bst_web_histogram(obj, name)
% BST_WEB_HISTOGRAM: Updates the bars of a histogram, after a change of one of its properties.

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

P = obj.P;
if (nargin >= 2) && ismember(name, {'numbins', 'binlimits', 'binwidth', 'data'})
    P.binedges = [];
    if strcmp(name, 'numbins')
        P.binwidth = [];
    elseif strcmp(name, 'binwidth')
        P.numbins = [];
    end
end
% Limits of the bins
if isempty(P.binedges)
    lim = P.binlimits;
    if isempty(lim)
        lim = [min(P.data), max(P.data)];
        if isempty(lim)
            lim = [0 1];
        elseif (lim(1) == lim(2))
            lim = lim + [-.5 .5];
        end
    end
    n = P.numbins;
    if isempty(n) && ~isempty(P.binwidth) && (P.binwidth > 0)
        n = max(1, ceil((lim(2) - lim(1)) / P.binwidth - 1e-6));
        lim(2) = lim(1) + n * P.binwidth;
    elseif isempty(n)
        % Rule of Scott
        width = 3.5 * std(P.data) / max(1, length(P.data)) ^ (1/3);
        n = 1;
        if (width > 0)
            n = min(1000, max(1, ceil((lim(2) - lim(1)) / width)));
        end
    end
    P.binedges = linspace(lim(1), lim(2), n + 1);
end
P.numbins  = length(P.binedges) - 1;
P.binwidth = P.binedges(2) - P.binedges(1);
% Number of values in each bin
n = histc(P.data, P.binedges);
n = [n(1:end-2), n(end-1) + n(end)];
widths = diff(P.binedges);
switch lower(P.normalization)
    case 'probability',   n = n / max(1, length(P.data));
    case 'countdensity',  n = n ./ widths;
    case 'pdf',           n = n ./ widths / max(1, length(P.data));
    case 'cumcount',      n = cumsum(n);
    case 'cdf',           n = cumsum(n) / max(1, length(P.data));
end
P.values = n;
obj.P = P;
% Bars
x1 = P.binedges(1:end-1);
x2 = P.binedges(2:end);
set(obj.H, 'Faces', reshape(1:4*length(n), 4, [])', ...
    'Vertices', [reshape([x1; x2; x2; x1], [], 1), reshape([0*n; 0*n; n; n], [], 1)]);
end
