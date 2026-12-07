function fstr = filepart(filedir, var)
%PART Return a requested part of a file path.

arguments
    filedir (1,1) string = string(pwd)
    var (1,1) string = "folder"
end

if nargin == 0
    fstr = filedir;
    return
end

filedir = char(filedir);
var = char(var);

if strcmpi(var, "folder") || strcmpi(var, "f")
    parentDir = fileparts(filedir);
    [~, fstr] = fileparts(parentDir);
    fstr = string(fstr);
    return
end

if strcmpi(var, "dir") || strcmpi(var, "d")
    fstr = string(fileparts(filedir));
    return
end

if strcmpi(var, "file") || strcmpi(var, "n")
    [~, fstr] = fileparts(filedir);
    fstr = string(fstr);
    return
end

if strcmpi(var, "ext") || strcmpi(var, "e")
    [~, ~, fstr] = fileparts(filedir);
    fstr = string(extractAfter(string(fstr), 1));
    return
end

if strcmpi(var, ".ext") || strcmpi(var, ".e")
    [~, ~, fstr] = fileparts(filedir);
    fstr = string(fstr);
    return
end

if strcmpi(var, "f.e") || strcmpi(var, "fe") || strcmpi(var, "n.e") || strcmpi(var, "ne")
    [~, name, ext] = fileparts(filedir);
    fstr = string([name, ext]);
    return
end

error("path:part:UnknownPart", "Unknown path part selector: %s", var);
end
