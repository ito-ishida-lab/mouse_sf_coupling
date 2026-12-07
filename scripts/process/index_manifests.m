%% Index of the manifests of data/final (pipeline rule manifest_index)
% Paths from sfc.paths (configs/paths.json). Checks every sidecar under the
% final root (artifact hash; inputs are checked by the validation tests) and
% writes the index manifest.json there, and a copy to the index root
% ({index}/artifacts.json), so that the record of what exists survives a loss
% of the data folders.

P = sfc.paths();
T = sfc.scan_manifests(P.root.final,'inputs',false);
disp(T)
assert(all(T.status=="ok"),'some artifacts differ from their manifests');
assert(strcmp(fullfile(P.root.final,'manifest.json'),fullfile(P.manifest_index)),'manifest_index is not <final>/manifest.json');
copyfile(P.manifest_index,P.manifest_index_git)
