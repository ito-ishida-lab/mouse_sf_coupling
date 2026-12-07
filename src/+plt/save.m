function save(h, saveName, ops, args)
% plt.save  Vector-first export wrapper for figures/axes
%
% --- Syntax ---
% plt.save(h, saveName, *ops, *args)
% h, handle to figure or axes
% saveName, string, file name or path
% ops, struct with specific options (optional)
% args, name-value paired arguments (optional)
%
% --- Behaviors ---
% - save to specified path if args.savePath is given
% - make a formatted file name if args.formatName is true
%   formatted name: figure_tag-save_name-timestamp.ext
% - defaults to '.png' if no file extension is given
% - auto-detects vector/raster output from extension ('.svg', '.eps', '.pdf' are vector)
% - defaults to transparent background for vector, white for raster
% - reliably restores figure/axes colors after saving with transparency
% - always saves an accompanying '.png' file when saving vector formats
% - also saves a MATLAB '.fig' file if args.saveFig is true
%
% --- Example ---
% fig = plt.fig([400,300]);
% plot(1:10);
% plt.save(gcf, 'myplot', 'dpi', 600, 'transparent', true);
%
% --- Revision History ---
% Oct, 2025, updated by R. Li

arguments
    h {mustBeA(h, {'matlab.ui.Figure', 'matlab.graphics.axis.Axes'})}
    saveName {mustBeTextScalar} = ''
    ops struct = struct()
    % behavior options
    args.savePath {mustBeTextScalar} = '' % save to this path if not empty
    args.formatName logical = false % make formatted name: tag-name-timestamp.ext
    args.saveFig logical = false % also save .fig file
    args.savePng logical = true % save accompanying PNG for vector formats
    args.append logical = false % for PDF only
    % output options
    args.dpi {mustBeNumeric} = 300
    args.vector = [] % auto-detect from extension if empty
    args.transparent = [] % auto-detect: true for vector, false for raster
end

ops = applyOps(ops, args);

% Format name if requested
if ops.formatName
    figH = ancestor(h, 'figure');
    figTag = iff(~isempty(figH.Tag), figH.Tag, 'fig');
    timestamp = datestr(now, 'yymmdd');
    [fpath, fname, ext] = fileparts(saveName);
    if isempty(fpath) && ~isempty(ops.savePath)
        fpath = ops.savePath;
        
    end
    %saveName = fullfile(fpath, sprintf('%s-%s-%s%s', figTag, fname, timestamp, ext));
    saveName = fullfile(fpath, sprintf('%s-%s%s', figTag, fname, ext));
end

% Apply save path if specified
if ~isempty(ops.savePath)
    [~, fname, ext] = fileparts(saveName);
    saveName = fullfile(ops.savePath, [fname, ext]);
end

[fpath, fname, ext] = fileparts(saveName);

% Default to PNG if no extension
if isempty(ext)
    ext = '.png';
end

savePath = fullfile(fpath, [fname, ext]);
basePathNoExt = fullfile(fpath, fname);

% Determine output type and background
isVector = ismember(lower(ext), {'.svg', '.pdf', '.eps'});

if isempty(ops.vector)
    ops.vector = isVector;
end

if isempty(ops.transparent)
    useTransparent = isVector; % Default: transparent for vector, opaque for raster
else
    useTransparent = ops.transparent; % User override
end

bc = iff(useTransparent, 'none', 'white');

% Handle transparency and restore colors robustly
if useTransparent
    figH = ancestor(h, 'figure');
    axAll = findall(figH, 'Type', 'axes');
    
    % Store original colors
    origFigColor = get(figH, 'Color');
    origAxColors = {};
    if ~isempty(axAll)
        origAxColors = get(axAll, 'Color');
        if ~iscell(origAxColors)
            origAxColors = {origAxColors}; % Normalize for single axis
        end
    end
    
    % Set to transparent and create cleanup object to restore colors on function exit
    set(figH, 'Color', 'none');
    if ~isempty(axAll)
        set(axAll, 'Color', 'none');
    end
    cleanupObj = onCleanup(@() restoreColors(figH, axAll, origFigColor, origAxColors));
end

% Main export logic
switch lower(ext)
    case '.pdf'
        ct = iff(ops.vector, 'vector', 'image');
        exportArgs = {'ContentType', ct, 'BackgroundColor', bc};
        if ops.append
            exportArgs = [exportArgs, {'Append', true}];
        end
        exportgraphics(h, savePath, exportArgs{:});
        
    case '.svg'
        try
            exportgraphics(h, savePath, 'ContentType', 'vector', 'BackgroundColor', bc);
        catch
            % Fallbacks for older MATLAB versions
            figH = ancestor(h, 'figure');
            if exist('export_fig', 'file') == 2
                export_fig(figH, savePath, '-svg', '-painters', sprintf('-r%d', ops.dpi));
            else
                print(figH, '-dsvg', '-vector', savePath);
            end
        end
        
    case '.eps'
        exportgraphics(h, savePath, 'ContentType', 'vector', 'BackgroundColor', bc);
        
    case {'.png', '.tif', '.tiff', '.jpg', '.jpeg'}
        % Save the primary raster file
        exportgraphics(h, savePath, 'Resolution', ops.dpi, 'BackgroundColor', bc);
        
    otherwise
        error('plt:save:UnsupportedExtension', 'Unsupported file extension: %s', ext);
end

% Save accompanying PNG if the primary format is vector
if ops.vector && ops.savePng
    pngPath = [basePathNoExt, '.png'];
    exportgraphics(h, pngPath, 'Resolution', ops.dpi, 'BackgroundColor', 'white');
end

% Save .fig file if requested
if ops.saveFig
    figPath = [basePathNoExt, '.fig'];
    figH = ancestor(h, 'figure');
    savefig(figH, figPath);
end

end

% --- Helper Functions ---

function restoreColors(figH, axAll, figColor, axColors)
% Restore original colors after saving with transparency
if ishandle(figH)
    set(figH, 'Color', figColor);
end
if ~isempty(axAll)
    for i = 1:numel(axAll)
        if ishandle(axAll(i))
            set(axAll(i), 'Color', axColors{i});
        end
    end
end
end

function y = iff(cond, a, b)
% Inline if statement
if cond
    y = a;
else
    y = b;
end
end