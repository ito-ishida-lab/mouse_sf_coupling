function run_step(script,pathsFile)
% RUN_STEP run one pipeline script with only code folders on the MATLAB path
%   sfc.run_step(script,pathsFile) is what each Snakefile rule calls from the
%   project root:
%       matlab -batch "addpath('src'); sfc.run_step('make_sc','configs/paths.json')"
%   It puts src, scripts/process and the code libraries of external on the path,
%   but no data folder, so a script reads only what sfc.paths gives it. It sets
%   SFC_PATHS to pathsFile for sfc.paths, then runs the script.
%   (external/ccf_streamline holds topview_project.m and also topview_100.mat; the
%   scripts read the latter through sfc.paths.)
root = pwd;
assert(isfile(fullfile(root,'configs','paths.json')),'Run from the project root');
addpath(fullfile(root,'src'))
addpath(fullfile(root,'scripts','process'))
addpath(genpath(fullfile(root,'external','BrainSpace','matlab')))
addpath(fullfile(root,'external','ccf_streamline'))
addpath(fullfile(root,'external','brainReg'))   % plt (ezPlot functions): src/+plt, since 2026-12-07
addpath(fullfile(root,'external','sciColorMap','colormaps'))
addpath(fullfile(root,'external','nrrd-matlab','src'))
setenv('SFC_PATHS',pathsFile)
fprintf('run_step %s with %s (%s)\n',script,pathsFile,string(datetime('now','TimeZone','Asia/Tokyo')))
started = tic;
evalin('base',script);   % the base workspace, apart from these variables
fprintf('run_step %s done in %.1f min\n',script,toc(started)/60)
end
