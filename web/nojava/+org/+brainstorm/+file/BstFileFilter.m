classdef BstFileFilter < handle
% BSTFILEFILTER: Stand-in for org.brainstorm.file.BstFileFilter when MATLAB runs without Java (web interface).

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

properties
    Suffixes    = {};
    Description = '';
    FormatName  = '';
end
methods
    function this = BstFileFilter(Suffixes, Description, FormatName)
        if ischar(Suffixes)
            Suffixes = {Suffixes};
        end
        this.Suffixes    = Suffixes;
        this.Description = Description;
        if (nargin >= 3)
            this.FormatName = FormatName;
        end
    end
    function value = getSuffixes(this)
        value = this.Suffixes;
    end
    function value = getDescription(this)
        value = this.Description;
    end
    function value = getFormatName(this)
        value = this.FormatName;
    end
    function isAccepted = accept(this, file)
        FileName = char(file);
        isAccepted = isfolder(FileName);
        [~, name, ext] = fileparts(FileName);
        name = [name, ext];
        for i = 1:length(this.Suffixes)
            suffix = this.Suffixes{i};
            if ismember(suffix, {'*', '.*'})
                isAccepted = true;
            elseif ismember(suffix(1), '._')
                % End of the name: .mat or .MAT, _data
                isAccepted = isAccepted || endsWith(name, suffix, 'IgnoreCase', suffix(1) == '.');
            else
                % Name of the file: config
                isAccepted = isAccepted || strcmp(name, suffix);
            end
        end
    end
end
end
