function ccf = getCCFdata
ccfPath = fullfile(fileparts(mfilename('fullpath')),'allenCCFMap.mat');
try
    % load allenCCFMap at the same file path as this function
    ccf = load(ccfPath);
catch
    warning('not find CCF data, select it')
[file_name, pathname] = uigetfile('*.mat', 'select ccf data');
ccfDir = fullfile(pathname, file_name);
ccf = load(ccfDir);
end

end