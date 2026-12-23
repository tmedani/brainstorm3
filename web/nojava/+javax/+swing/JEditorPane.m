classdef JEditorPane < javax.swing.JTextArea
% JEDITORPANE: Stand-in for javax.swing.JEditorPane when MATLAB runs without Java (web interface).
% Text with a format (HTML).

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
    ContentType = 'text/plain';
end
methods
    function this = JEditorPane(contentType, text)
        if (nargin >= 2)
            this.ContentType = contentType;
            this.Text        = text;
        end
    end
    function setContentType(this, value)
        this.ContentType = char(value);
        this.touch();
    end
    function setEditorKit(this, varargin) %#ok<INUSD>
        this.setContentType('text/html');
    end
    function setDocument(this, varargin), end %#ok<INUSD,MANU>
    % Page of the help: the pictures are included in the text
    function setPage(this, url)
        file = regexprep(char(url), '^file:/*(?=[A-Za-z]:|/)', '');
        folder = fileparts(file);
        text = fileread(file);
        names = unique(regexp(text, '(?<=src=")[^":]+\.(?:gif|png|jpg)(?=")', 'match'));
        for i = 1:length(names)
            fid = fopen(fullfile(folder, names{i}), 'r');
            if (fid >= 0)
                bytes = fread(fid, Inf, '*uint8');
                fclose(fid);
                [tmp__, tmp__, fExt] = fileparts(names{i}); %#ok<ASGLU>
                text = strrep(text, ['src="' names{i} '"'], ['src="data:image/' strrep(fExt(2:end), 'jpg', 'jpeg') ';base64,' matlab.net.base64encode(bytes(:)') '"']);
            end
        end
        this.ContentType = 'text/html';
        this.setText(text);
    end
end
end
