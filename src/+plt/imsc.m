function fH = imsc(im,ops,args)
% display image with given colors
%
% --- Syntax ---
% fH = imsc(im, *ops, *args)
% im: input image
% clim: color limits [clow, chigh]
% cm: colormap
% bgMask: logical mask for background pixels
% bgValue: pixel value for background pixels
% bgColor: color for background pixels
% bgAlpha: alpha value for background pixels
% fH: figure handle

arguments
    im (:,:)
    ops struct = struct()
    args.clim double = []; % color limit
    args.cm {mustBeColor} = gray(256); % colormap
    args.bgMask logical = [];
    args.bgValue double = NaN;
    args.bgColor = [];
    args.bgAlpha double = 0; % alpha value for background
    args.fig = [];
    args.tag = 'imsc';
    
end

ops = applyOps(ops,args);

if isempty(ops.fig)
    h = fig(400);
    h.Name = ops.tag;
    h.Tag = ops.tag;
else
    h = figure(ops.fig);
    h.NumberTitle = 'off';
    h.Name = ops.tag;
    h.Tag = ops.tag;
end

if isempty(ops.clim)
    colorlimit = getclim(im);
else
    colorlimit = ops.clim;
end

% create background mask
if ~isempty(ops.bgMask)
    assert(isequal(size(ops.bgMask),size(im)),'bgMask size must match image size');
    bg = ops.bgMask;
else
    if isnan(ops.bgValue)
        bg = isnan(im);
    else
        bg = (im == ops.bgValue);
    end
end

% set background pixels to a value outside colorlimit range for visualization
imDisplay = im;
% if bgValue is NaN and bgColor is empty, just set alpha of NaN pixels to 0
if isnan(ops.bgValue) && isempty(ops.bgColor)
    cm = ops.cm; % add background color to colormap
    % display the image
    imH = imagesc(imDisplay,colorlimit);
    set(imH, 'AlphaData', ~bg + bg * ops.bgAlpha);
    axis image off;
    colormap(cm);
else
    if isempty(ops.bgColor)
        ops.bgColor = [1,1,1]; % default background color is white
    end
    % imDisplay(bg) = min(im(:))-1e-6; % set background to minimum colorlimit value
    % cm = [ops.bgColor; ops.cm]; % add background color to colormap
    % % display the image
    % imH = imagesc(imDisplay);
    % set(imH, 'AlphaData', ~bg + bg * ops.bgAlpha);
    % axis image off;
    % colormap(cm);
    
    % convert grayscale image to RGB using the current colormap
    cm = ops.cm;
    nColors = size(cm,1);
    clim = colorlimit;
    if clim(2) > clim(1)
        t = (im - clim(1)) / (clim(2) - clim(1));
    else
        t = zeros(size(im));
    end
    t = max(min(t,1),0);
    idx = round(t*(nColors-1)) + 1;
    idx(isnan(idx) | isinf(idx)) = 1;
    rgbIm = ind2rgb(idx, cm);
    
    % overwrite background pixels with the background color
    for k = 1:3
        channel = rgbIm(:,:,k);
        channel(bg) = ops.bgColor(k);
        rgbIm(:,:,k) = channel;
    end
    
    % display the RGB image and apply alpha
    imH = image(rgbIm);
    alphaData = ones(size(bg));
    alphaData(bg) = ops.bgAlpha;
    set(imH, 'AlphaData', alphaData);
    axis image off;
    colormap(cm);
end

cb = colorbar;
cb.FontSize = 14;
%cb.TickLabels = round(linspace(colorlimit(1),colorlimit(2),length(cb.Ticks)),2);

if nargout >= 1; fH = gcf; end

end
