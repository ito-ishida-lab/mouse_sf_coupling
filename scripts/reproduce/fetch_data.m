function T = fetch_data(opts)
%FETCH_DATA Get the large data files from Zenodo and check them.
%   fetch_data() puts each file listed in data/zenodo_files.csv in its place
%   under data/final and checks its size and SHA-256 against the list. A file
%   already in place with the right SHA-256 is kept. Any other file is taken
%   from data/zenodo/ if it is there, which is where a manual download goes
%   (data/zenodo/PUT_ZENODO_FILES_HERE.md). Such a file is checked and then
%   moved into place; if it fails the check, it stays in data/zenodo. If the
%   file is not there, it is downloaded from the Zenodo record pinned below,
%   and a download that fails the check is deleted.
%
%   fetch_data('From', folder) copies the files from another folder that holds
%   the record's files. The folder is left as it is.
%
%   T = fetch_data(...) returns a table: file, status ("present", "moved",
%   "copied" or "downloaded"), sha256.
%
%   Needed by: Figs. 2b, S2b and S4e, and the check of the coupling map in
%   docs/core_analysis.md. The other panels draw from the files in
%   data/final alone; Fig. S7c is not redrawn (its features are made only by
%   the pipeline, export_sfig_7.m, and are not shipped).
%   The cell-type maps (data/interim/celltype_maps.mat) are not needed by the
%   figures; the pipeline's cell-type steps read them.
arguments
    opts.From (1,1) string = ""
end
RECORD = "";   % Zenodo record number of version 1, set at release (see README.md)

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));   % the repository (scripts/reproduce/..)
L = readtable(fullfile(root,'data','zenodo_files.csv'),'TextType','string','Delimiter',',');
T = table('Size',[0 3],'VariableTypes',["string","string","string"], ...
    'VariableNames',["file","status","sha256"]);
for i = 1:height(L)
    dest = fullfile(root, L.project_path(i));
    if isfile(dest) && file_sha256(dest) == L.sha256(i)
        T(end+1,:) = {L.project_path(i), "present", L.sha256(i)}; %#ok<AGROW>
        continue
    end
    if ~isfolder(fileparts(dest)), mkdir(fileparts(dest)); end
    manual = fullfile(root, 'data', 'zenodo', L.name(i));
    if opts.From == "" && isfile(manual)
        [h, msg] = check_file(manual, L(i,:));
        if msg ~= ""
            error('fetch_data:hash', '%s; the file was left in data/zenodo', msg);
        end
        movefile(manual, dest);
        T(end+1,:) = {L.project_path(i), "moved", h}; %#ok<AGROW>
        continue
    end
    tmp = dest + ".part";
    if opts.From ~= ""
        copyfile(fullfile(opts.From, L.name(i)), tmp);
        how = "copied";
    else
        assert(RECORD ~= "", 'fetch_data:record', ...
            ['The Zenodo record is not pinned in this copy of fetch_data.m. Download the ' ...
             'files by hand into data/zenodo (data/zenodo/PUT_ZENODO_FILES_HERE.md) and ' ...
             'run fetch_data again.']);
        url = sprintf('https://zenodo.org/records/%s/files/%s?download=1', RECORD, L.name(i));
        fprintf('downloading %s (%.0f MB)\n', L.name(i), L.size(i)/1e6);
        websave(tmp, url, weboptions('Timeout', 600));
        how = "downloaded";
    end
    [h, msg] = check_file(tmp, L(i,:));
    if msg ~= ""
        delete(tmp);
        error('fetch_data:hash', '%s; the %s file was deleted', msg, how);
    end
    movefile(tmp, dest);
    T(end+1,:) = {L.project_path(i), how, h}; %#ok<AGROW>
end

disp(T)
end

function [h, msg] = check_file(file, row)
% SHA-256 of the file; msg is "" when its size and SHA-256 match the list
s = dir(file);
h = file_sha256(file);
msg = "";
if s.bytes ~= row.size || h ~= row.sha256
    msg = string(sprintf('%s: %d bytes, SHA-256 %s; data/zenodo_files.csv says %d bytes, %s', ...
        row.name, s.bytes, h, row.size, row.sha256));
end
end

function h = file_sha256(file)
% SHA-256 of a file, read in blocks of 64 MB
md = java.security.MessageDigest.getInstance('SHA-256');
fid = fopen(file,'r'); assert(fid > 0,'cannot open %s',file);
c = onCleanup(@() fclose(fid));
while true
    b = fread(fid, 2^26, '*uint8');
    if isempty(b), break, end
    md.update(typecast(b,'int8'));
end
h = string(lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[])));
end
