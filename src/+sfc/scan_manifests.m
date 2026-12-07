function T = scan_manifests(root,args)
% SCAN_MANIFESTS check every artifact sidecar under root and rebuild its index
%   T = sfc.scan_manifests(root) reads each <file>.json with kind
%   "artifact-manifest" under root (default data/final), re-hashes the artifact
%   and every recorded input, and writes the index root/manifest.json (one
%   entry per artifact: manifest, artifact, is, producer, created, hash,
%   inputs as path@hash). T has one row per artifact:
%
%     artifact   the artifact path as recorded
%     status     "ok", "missing" or "changed" (the artifact itself)
%     inputs     "ok", "not checked", or the inputs that are missing or changed
%
%   sfc.scan_manifests(root,'inputs',false) skips the inputs. Run from the
%   project root (recorded paths are relative to it).
arguments
    root {mustBeTextScalar} = fullfile('data','final')
    args.inputs logical = true
    args.index logical = true
end
files = dir(fullfile(root,'**','*.json'));
rows = cell(0,3); index = {};
for f = files'
    path = fullfile(f.folder,f.name);
    m = jsondecode(fileread(path));
    if ~isstruct(m) || ~isfield(m,'kind') || ~strcmp(m.kind,'artifact-manifest'), continue, end
    status = check(m.artifact,m.hash);
    inStatus = "not checked";
    inputs = strings(0,1);
    if isfield(m,'inputs') && ~isempty(m.inputs)
        in = m.inputs; if ~iscell(in), in = num2cell(in); end   % a cell when fields differ
        p = cellfun(@(x) string(x.path),in(:)); h = cellfun(@(x) string(x.hash),in(:));
        inputs = p + "@" + h;
        if args.inputs
            s = arrayfun(@check,p,h);
            bad = s~="ok";
            inStatus = "ok";
            if any(bad), inStatus = strjoin(p(bad) + " " + s(bad),"; "); end
        end
    end
    rows(end+1,:) = {string(m.artifact),status,inStatus}; %#ok<AGROW>
    index{end+1} = struct('manifest',replace(string(erase(path,[pwd filesep])),"\","/"), ...
        'artifact',string(m.artifact),'is',string(m.semantic.is),'producer',string(m.producer.script), ...
        'created',string(m.created),'hash',string(m.hash),'inputs',{cellstr(inputs)}); %#ok<AGROW>
end
T = cell2table(rows,'VariableNames',{'artifact','status','inputs'});
if args.index
    fid = fopen(fullfile(root,'manifest.json'),'w','n','UTF-8');
    fprintf(fid,'%s\n',jsonencode(index,'PrettyPrint',true));
    fclose(fid);
end
end

function s = check(path,hash)
if ~isfile(path)
    s = "missing";
elseif "sha256:"+sfc.sha256(path) == string(hash)
    s = "ok";
else
    s = "changed";
end
end
