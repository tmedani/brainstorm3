function sXml = in_xml(XmlFile)
% IN_XML: Same as toolbox/io/in_xml.m, without Java (web interface).
%
% USAGE:  sXml = in_xml(XmlFile)   : Read a file
%         sXml = in_xml(XmlText)   : Read a text that starts with "<"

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

% The files and the web pages mentioned in the XML file are not read
parser = matlab.io.xml.dom.Parser();
parser.Configuration.AllowDoctype            = true;
parser.Configuration.LoadExternalDTD         = false;
parser.Configuration.DisableEntityResolution = true;
parser.Configuration.Namespaces              = false;
if (XmlFile(1) == '<')
    docXml = parser.parseString(XmlFile);
else
    docXml = parser.parseFile(XmlFile);
end
node = docXml.getDocumentElement();
node.normalize();
sXml.(file_standardize(char(node.getNodeName()))) = ParseTree(node);
end


%% ===== PARSE TREE =====
% Same rules as in toolbox/io/in_xml.m
function sNode = ParseTree(node)
    sNode = struct();
    % Get node attributes
    attrList = node.getAttributes();
    for iAttr = 0:(attrList.getLength()-1)
        attr = attrList.item(iAttr);
        sNode.(file_standardize(char(attr.getNodeName()))) = char(attr.getNodeValue());
    end
    % Process children
    child = node.getFirstChild();
    while ~isempty(child)
        switch (double(child.getNodeType()))
            case 1   % Element
                childName = file_standardize(char(child.getNodeName()));
                sChild = ParseTree(child);
                % Keep child only if there is info in it
                if ~isempty(fieldnames(sChild))
                    if ~isfield(sNode, childName)
                        sNode.(childName) = sChild;
                    else
                        iNode  = length(sNode.(childName)) + 1;
                        fields = fieldnames(sChild);
                        for iField = 1:length(fields)
                            sNode.(childName)(iNode).(fields{iField}) = sChild.(fields{iField});
                        end
                    end
                elseif ~isfield(sNode, childName)
                    sNode.(childName) = [];
                end
            case 3   % Text
                sNode = AddText(sNode, 'text', child);
            case 4   % CDATA
                sNode = AddText(sNode, 'cdata', child);
            case 8   % Comment
                sNode = AddText(sNode, 'comment', child);
            otherwise
                fprintf('Ignored node type: %d\n', double(child.getNodeType()));
        end
        child = child.getNextSibling();
    end
end

function sNode = AddText(sNode, fieldName, child)
    nodeText = strtrim(char(child.getNodeValue()));
    if ~isempty(nodeText)
        sNode.(fieldName) = nodeText;
    end
end
