function m = write_manifest(artifact,args)
% WRITE_MANIFEST write the provenance sidecar <artifact>.json of a data file
%   m = sfc.write_manifest(artifact,'producer',script,'inputs',inputs, ...
%       'is',text,'legend',legend)
%
%   artifact  the file the sidecar describes; it must exist
%   producer  the script that wrote the artifact (repository path)
%   inputs    string array of input paths, or a table with variables path and
%             made_by (the script that made an intermediate input, or "")
%   is        one line: what the artifact is
%   legend    struct: each column or variable -> its meaning and units
%
%   Format: artifact manifest (kind artifact-manifest,
%   schema_version 1). Paths inside the repository are written relative to it
%   with forward slashes. producer.version is the git commit, with "+modified"
%   when the script differs from it. Run from the project root.
arguments
    artifact {mustBeTextScalar}
    args.producer {mustBeTextScalar}
    args.inputs = strings(0,1)
    args.is {mustBeTextScalar} = ""
    args.legend struct = struct()
end
inputs = args.inputs;
if ~istable(inputs)
    inputs = string(inputs);
    inputs = table(inputs(:),strings(numel(inputs),1),'VariableNames',{'path','made_by'});
end
rec = cell(1,height(inputs));
for k = 1:height(inputs)
    r = struct('path',repo_path(inputs.path(k)),'hash',"sha256:"+sfc.sha256(inputs.path(k)));
    if strlength(inputs.made_by(k)) > 0, r.made_by = inputs.made_by(k); end
    rec{k} = r;
end
[~,commit] = system('git rev-parse --short HEAD');
[~,dirty] = system(sprintf('git status --porcelain -- "%s"',args.producer));
gitVersion = "git:" + strtrim(string(commit));
if strlength(strtrim(string(dirty))) > 0, gitVersion = gitVersion + "+modified"; end

m = struct('kind',"artifact-manifest",'schema_version',1, ...
    'artifact',repo_path(artifact),'hash',"sha256:"+sfc.sha256(artifact), ...
    'created',string(datetime('now','TimeZone','Asia/Tokyo','Format','yyyy-MM-dd''T''HH:mm:ssXXX')), ...
    'producer',struct('script',repo_path(args.producer),'hash',"sha256:"+sfc.sha256(args.producer), ...
        'version',gitVersion,'matlab',"MATLAB " + string(version)), ...
    'inputs',{rec}, ...
    'semantic',struct('is',string(args.is),'legend',args.legend));
fid = fopen([char(artifact) '.json'],'w','n','UTF-8');
assert(fid~=-1,'Cannot write the sidecar of %s',artifact);
fprintf(fid,'%s\n',jsonencode(m,'PrettyPrint',true));
fclose(fid);
end

function p = repo_path(p)
% repository-relative path with forward slashes; absolute outside the repository
p = replace(string(p),"\","/");
root = replace(string(pwd),"\","/") + "/";
if ~startsWith(p,lettersPattern(1)+":") && ~startsWith(p,"/")
    p = root + p;
end
if startsWith(lower(p),lower(root))
    p = extractAfter(p,strlength(root));
end
end
