classdef BstDownload < handle
% BSTDOWNLOAD: Replaces the Java window that downloads a file, see DownloadFile in gui_brainstorm.m.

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

properties (Access = private)
    Url;
    File;
    Title;
    Result = -1;
    Message = '';
end
methods
    function this = BstDownload(srcUrl, destFile, wndTitle, varargin)
        this.Url   = srcUrl;
        this.File  = destFile;
        this.Title = wndTitle;
    end
    % The function returns only at the end
    function download(this, varargin)
        if ~isfolder(fileparts(this.File))
            mkdir(fileparts(this.File));
        end
        bst_progress('start', this.Title, 'Downloading...');
        this.Message = bst_websave(this.File, this.Url);
        this.Result  = double(isempty(this.Message));
        bst_progress('stop');
    end
    % 1 = file downloaded, 0 = error
    function value = getResult(this)
        value = this.Result;
    end
    function value = getMessage(this)
        value = this.Message;
    end
end
end
