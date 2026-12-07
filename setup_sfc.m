function setup_sfc()
%SETUP_SFC Put the code of this repository on the MATLAB path.
%   setup_sfc() adds the analysis code (src/+sfc), the plotting functions
%   (src/+plt), the pipeline, figure and reproduce scripts and the bundled libraries
%   (external/, and BrainSpace once it is cloned there; see
%   external/README.md) to the path, and makes the repository root the working
%   folder: every script reads and writes paths relative to it (data/final,
%   figures/rebuilt).
%
%   Then: fetch_data (the large files from Zenodo) and run_figures.
root = fileparts(mfilename('fullpath'));
if ~strcmp(pwd, root)
    cd(root)
    fprintf('setup_sfc: working folder is now %s\n', root);
end
addpath(root)
addpath(fullfile(root,'src'))                              % +sfc analysis, +plt plotting
addpath(fullfile(root,'scripts','process'))                % pipeline steps (Snakefile)
addpath(fullfile(root,'scripts','results'))                % figure scripts make_*
addpath(fullfile(root,'scripts','reproduce'))              % fetch_data, run_figures, check_figures
addpath(fullfile(root,'configs'))
brainspace = fullfile(root,'external','BrainSpace','matlab');
if isfolder(brainspace)
    addpath(genpath(brainspace))                            % for the pipeline only
else
    fprintf(['setup_sfc: BrainSpace is not in external/BrainSpace; the figures do not need ' ...
        'it, the pipeline does (external/README.md)\n']);
end
addpath(fullfile(root,'external','brainReg'))
addpath(fullfile(root,'external','ccf_streamline'))
addpath(fullfile(root,'external','nrrd-matlab','src'))
addpath(fullfile(root,'external','sciColorMap','colormaps'))
addpath(fullfile(root,'external','tol_colors'))
fprintf('setup_sfc: path set (MATLAB %s)\n', version('-release'));
end
