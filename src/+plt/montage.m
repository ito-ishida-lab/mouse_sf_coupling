function fH = montage(im,ops,args)
% embedding multiple images into a single image
% see also tiles
%
% --- Syntax ---
% fH = montage(im,*ops,*args)
% im, a 3d array of gray-scale images
% ops, a struct with specific options (optional)
% arg, name-value paired arguments (optional)
% layout [nRow,nCol,Vr,Hr], layout
% - Vr, gap_vertical/img_height ratio
% - Hr, gap_horizontal/img_width ratio
% backValue, background value for margin regions
%
% --- Example ---
% img1 = imread('cameraman.tif');
% plt.montage(cat(3,img1,img1,img1),"layout",[2,2,0.05,0.05],"backValue",0);
%
% --- Revision History ---
% Sep, 2020 written by R.Li
% Jun, 2023 updated by R.Li
% Jul, 2024 updated by R.Li
% Oct, 2025 updated by R.Li

arguments
    im {mustBeNumeric}
    ops struct = struct()
    args.index = []; % image order
    args.clim = []; % color limits
    args.cm {mustBeColor} = gray(256); % colormap
    args.layout = []; % layout and margin
    args.showcb logical = true; % show colorbar
    args.backValue = nan; % background value for margin regions
    args.fig = []; % pass a figure handle to plot
    args.tag = 'montage';
end

ops = applyOps(ops,args);


%% check inputs
if isempty(ops.index)
    ops.index = 1:size(im,3);
end

im = double(im(:,:,ops.index));
imhNum = size(im,3);

if isempty(ops.layout)
    ncols = ceil(sqrt(imhNum));
    nrows = ceil(imhNum/ncols);
    layout = [nrows, ncols, 0, 0];
else
    layout = ops.layout;
end

if isempty(ops.clim)
    clim = getclim(im);
else
    clim = ops.clim;
end

%% embedding the image
gap_width = floor(layout(4) * size(im,2));
gap_height = floor(layout(3) * size(im,1));

if layout(1) * layout(2) < imhNum
    warning('wrong layout, use default instead')
    ncols = ceil(sqrt(imhNum));
    nrows = ceil(imhNum/ncols);
else
    nrows = layout(1);
    ncols = layout(2);
end

img_width = size(im,2);
img_height = size(im,1);

M_width = (ncols - 1) * gap_width + ncols * img_width;
M_height = (nrows - 1) * gap_height + nrows * img_height;

M = ops.backValue * ones(M_height,M_width,class(im(1)));

for i = 1:imhNum
    [c_id, r_id] = ind2sub([ncols, nrows], i);
    r_pos(1) = 1 + gap_height * (r_id - 1) + img_height * (r_id - 1);
    r_pos(2) = gap_height * (r_id - 1) + img_height * r_id;
    c_pos(1) = 1 + gap_width * (c_id - 1) + img_width * (c_id - 1);
    c_pos(2) = gap_width * (c_id - 1) + img_width * c_id;
    M(r_pos(1):r_pos(2),c_pos(1):c_pos(2)) = im(:,:,i);
end

figsize = [size(M,2), size(M,1)] + [50*ops.showcb,0];
figsize(1) = min(1000,figsize(1));
figsize(2) = min(800,figsize(2));

if isempty(ops.fig)
    h = fig(figsize);
    h.Name = ops.tag;
    h.Tag = ops.tag;
else
    h = figure(ops.fig);
    h.NumberTitle = 'off';
    h.Name = ops.tag;
    h.Tag = ops.tag;
end

mapImg = imagesc(M,clim);
colormap(ops.cm)
set(mapImg,'AlphaData',~isnan(M)); %make NaNs transparent.
axis off; axis image;

if ops.showcb; colorbar("TickDirection","out"); end

if nargout > 0
    fH = h;
end

end
