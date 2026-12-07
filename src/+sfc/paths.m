function P = paths(file)
% PATHS full paths of the pipeline's files
%   P = sfc.paths() reads the file named by the environment variable SFC_PATHS,
%   or configs/paths.json. P.<key> is the path of each entry of "files" (a
%   char, or a string array for a list), with '{root}' replaced by the root's
%   path; P.root.<name> is each root; P.file is the file read.
%   P = sfc.paths(file) reads that file.
%
%   A file with "extends" starts from the file it names and overrides its
%   roots and files (configs/paths_rebuild.json). The Snakefile reads the same
%   files the same way. Relative paths are relative to the project root, the
%   working folder of every pipeline step.
if nargin < 1 || isempty(file)
    file = getenv('SFC_PATHS');
    if isempty(file), file = fullfile('configs','paths.json'); end
end
cfg = read(file);
P.root = cfg.roots;
for key = string(fieldnames(cfg.files))'
    v = cfg.files.(key);
    if iscell(v)
        P.(key) = cellfun(@(s) resolve(s,cfg.roots),string(v));
    else
        P.(key) = char(resolve(v,cfg.roots));
    end
end
P.file = file;
end

function cfg = read(file)
cfg = jsondecode(fileread(file));
if isfield(cfg,'extends')
    base = read(cfg.extends);
    for part = ["roots","files"]
        if isfield(cfg,part)
            for f = string(fieldnames(cfg.(part)))'
                base.(part).(f) = cfg.(part).(f);
            end
        end
    end
    cfg = base;
end
end

function p = resolve(spec,roots)
p = string(spec);
for r = string(fieldnames(roots))'
    p = replace(p,"{"+r+"}",roots.(r));
end
assert(~contains(p,"{"),'sfc:paths:root','Unknown root in %s',spec);
end
