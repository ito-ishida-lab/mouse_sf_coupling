function [mask,h]=imMask(imin,reFlg,autoFlg)
% imMask manually or automatically creat a mask struct of data mask

% INPUT
% imin[XYT/XY], imaging data frame(s)
% reFlg[logical], 1 retrive the mask when imin has been masked (optional)
% autoFlg[logical], automatically mask (optional)

% OUTPUT
% mask[struct], contains info of mask
% mask.bitmap[matrix], bitmap mask
% mask.FOV[matrix], FOV after masked
% mask.maskind[vector] index of masked areas

% USAGE
% mask = imMask(stack);
% mask.bitmap has value 1 in area of interest
% mask.maskind contains indeces of mask.bitmap == 1
% mask.FOV indicate which region is masked

% DEPENDENCE
% image processing toolbox

% written by Ruix.Li in Oct, 2019
% -modified in Dec, 2019, optimize the method
% --modified in Jan, 2021, rename mask.mask to mask.bitmap
% -- modified in Apr, 2021, add automatic method
% --- modified in Jul, 2021, use drawpolygon as default

% automatic mask assumes dark region to be masked

dim=size(imin);

if length(dim)>3 || length(dim)<2
    error('bad input');
end

if exist('autoFlg', 'var') && autoFlg == 1
    
    if length(dim)==3
        fov = rescale(std(imin,0,3),0,1);
    else
        fov = rescale(imin,0,1);
    end
    
    se = strel('disk',round(size(fov,1)/20));
    cfov = imclose(fov, se);
    midx = cfov < 0.5*mean(cfov(:));
    bitmap = ones(size(cfov));
    bitmap(midx) = 0;
    bitmap = imopen(bitmap, se);
    mask.bitmap = bitmap;
    mask.maskind = find(bitmap);
    
    h = figure('Position', [400,200,480,480]);
    squareSize = 8;
    nSquare = round(max(size(fov))/(2*squareSize)) + 1;
    imChecker = checkerboard(squareSize, nSquare, nSquare);
    imCheckerResize = imChecker(1:size(fov,1), 1:size(fov,2));
    masked_img = fov;
    masked_img(bitmap==0) = imCheckerResize(bitmap==0);
    imagesc(masked_img);
    axis equal; axis ij; axis tight; axis off;
    colormap(gray);
    
    mask.FOV = masked_img;
    
else
    
    if ~exist('reFlg','var') || reFlg == 0
        
        if length(dim)==3
            fov = rescale(imin(:,:,1));
        else
            fov = rescale(imin);
        end
        
        h = figure('Position', [400,200,480,480]);
        hold on;
        imagesc(fov);
        axis equal; axis ij; axis tight; axis off;
        colormap(gray);
        
        disp('draw ploygon with left click')
        disp('right click at last point')
        disp('drag for adjustment')
        disp('double click on the mask to confrim')
        
        try 
            temproi = drawpolygon;
            waitforclick(temproi);

        catch
            temproi = impoly;
            wait(temproi);
        end
        
        bitmap=createMask(temproi);
        squareSize = 8;
        nSquare = round(size(fov,1)/(2*squareSize)) + 1;
        imChecker = checkerboard(squareSize, nSquare, nSquare);
        imCheckerResize = imChecker(1:size(fov,1), 1:size(fov,2));
        masked_img = fov;
        masked_img(bitmap==0) = imCheckerResize(bitmap==0);
        imagesc(masked_img);
        axis equal; axis ij; axis tight; axis off;
        colormap(gray);
        
        maskind = find(bitmap);
        mask = struct;
        mask.bitmap = bitmap;
        mask.FOV = masked_img;
        mask.maskind = maskind;
        
    else
        disp('retrive mask')
        if length(dim)==3
            fov = imin(:,:,1);
        else
            fov = imin;
        end
        bitmap = fov;
        bitmap(bitmap~=0) = 1;
        maskind = find(bitmap);
        mask = struct;
        mask.bitmap = bitmap;
        squareSize = 8;
        nSquare = round(size(fov,1)/(2*squareSize)) + 1;
        imChecker = checkerboard(squareSize, nSquare, nSquare);
        imCheckerResize = imChecker(1:size(fov,1), 1:size(fov,2));
        masked_img = fov;
        masked_img(bitmap==0) = imCheckerResize(bitmap==0);
        imagesc(masked_img);
        axis equal; axis ij; axis tight; axis off;
        colormap(gray);
        drawnow
        mask.FOV = masked_img;
        mask.maskind = maskind;
    end
    
end

end

function pos = waitforclick(hROI)

% Listen for mouse clicks on the ROI
l = addlistener(hROI,'ROIClicked',@clickCallback);

% Block program execution
uiwait;

% Remove listener
delete(l);

% Return the current position
pos = hROI.Position;

end

function clickCallback(~,evt)

if strcmp(evt.SelectionType,'double')
    uiresume;
end

end