function imH = imv(im,clim,cm)
% visualize images

% INPUT
% im can be a vector, imv true to reshape it into a square matrix
% im can be a matrix, imv treat it as a gray-scale image
% im can be a X-Y-3 tensor, imv treat it as an RGB image
% im can be a X-Y-T tensor, imv will average it along T and visualize it
% im can be a cell (future plan)
% clim, color range, defined as [clow, chigh]

% written by Ruix.Li in Sep, 2021

if nargin == 0; im = imread(getfile('*')); end
if nargin < 3; cm = gray(256); end

if size(im,1) == 1 && sqrt(size(im,2)) == round(sqrt(size(im,2)))
    d = sqrt(size(im,2));
    if d ~= round(d); return; end
    im = reshape(im,d,d);
end

if size(im,2) == 1 && sqrt(size(im,1)) == round(sqrt(size(im,1)))
    d = sqrt(size(im,1));
    im = reshape(im,d,d);
end

if ismatrix(im)
    if ~exist('clim','var'); clim = getclim(im); end
    h = imagesc(im,clim);
    axis tight; axis equal; axis off;
    colormap(cm)
    colorbar
    
elseif size(im,3) == 3
    h = imshow(im);
else
    im = mean(im,3);
    if ~exist('clim','var'); clim = getclim(im); end
    h = imagesc(im,clim);
    axis tight; axis equal; axis off;
    colormap(cm)
    colorbar
end

if nargout >= 1; imH = h; end

end