function fH = im(im,ops,args)
% visualize an image
%
% --- Syntax ---
% imH = plt.im(im,*ops,*args)
% im can be a vector, reshape it into a square matrix
% im can be a matrix, treat it as a gray-scale image
% im can be a X-Y-3 tensor, treat it as an RGB image
% im can be a X-Y-Z tensor, average it along 3rd (Z) dim and visualize it
% im can be a cell, stitch each element in the cell into a single image
% ops, a struct with options (optional)
% args, name-value paired arguments (optional)
%
% --- Example ---
% img1 = imread('cameraman.tif');
% img2 = imread('peppers.png');
% plt.im(img1) % display gray-scale image
% plt.im(img2) % display RGB image
% plt.im({img1, img2(:,:,1)}); % display stitched image
%
% --- Revision History ---
% Sep, 2021, written by Ruix.Li
% Jul, 2024, updated by Ruix.Li
% Oct, 2025, updated by Ruix.Li

arguments
    im
    ops struct = struct()
    args.clim {mustBeNumeric} = [] % clim, color range, defined as [clow, chigh]
    args.cm (:,3) {mustBeColor} = gray(256); % cm, colormap of the image
    args.showcb logical = 1; % whether to show color bar
    args.fig = []; % pass a figure handle to plot
    args.tag = 'im';
end

ops = applyOps(ops,args);

% stitch cell array into a single image
if iscell(im); im = stitch(im); end

% try reshape vector into an image
if size(im,1) == 1 && sqrt(size(im,2)) == round(sqrt(size(im,2)))
    d = sqrt(size(im,2));
    if d ~= round(d); return; end
    im = reshape(im,d,d);
end

if size(im,2) == 1 && sqrt(size(im,1)) == round(sqrt(size(im,1)))
    d = sqrt(size(im,1));
    im = reshape(im,d,d);
end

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

if ismatrix(im)
    if isempty(ops.clim); ops.clim = getclim(im); end
    h = imagesc(im,ops.clim);
    set(h, 'AlphaData', ~isnan(im));
    axis tight; axis image; axis off;
    colormap(gca,ops.cm)
    if ops.showcb; colorbar; end
    
elseif size(im,3) == 3
    h = imshow(im);
else
    im = mean(im,3);
    if isempty(ops.clim); ops.clim = getclim(im); end
    h = imagesc(im,ops.clim);
    axis tight; axis image; axis off;
    colormap(gca,ops.cm)
    if ops.showcb; colorbar("TickDirection","out"); end
end

if nargout >= 1; fH = h; end

end