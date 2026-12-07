function dataOut = alignToCCF(dataIn,CCFd)
% align image data to allen CCF Map by affine transform

% INPUT 
% dataIn[XYN], a stack of image planes for alignment
% CCFd[struct], CCF transformation data

% OUTPUT
% imOut[XYN], imStack after transformation

% written by Ruix.Li in Dec,2019

[d1,d2,N] = size(dataIn);

rz = 512/d1;

if d1 ~= d2; warning('FOV better be square'); end

if ~exist('CCFd','var')
    
    ccf = getCCFdata;
    refPtXY = ccf.refPtsXY_SP/rz;
    bregmaXY = ccf.bregmaXY_SP/rz;

    fixpoints = [refPtXY; bregmaXY];

    regpoints = getRegPts(rescale(dataIn(:,:,1)),ccf);

    tform = fitgeotrans(regpoints,fixpoints,'affine');

    [tfx,tfy] = transformPointsForward(tform,regpoints(:,1),regpoints(:,2));
    
    tferrors = sqrt((tfx - fixpoints(:,1)).^2 + (tfy - fixpoints(:,2)).^2);
    
    fprintf('apply affine transform with averaged %.2f pix error\n', mean(tferrors))

else
    tform = CCFd.tform;
end

dataout = zeros(size(dataIn));

for i = 1:N
    ims = imwarp(dataIn(:,:,i),tform,'nearest','OutputView',imref2d(size(dataIn(:,:,1))));
    indx = ims==0;
    ims(indx) = NaN;
    dataout(:,:,i) = ims;
end

if N == 1 && nargout == 0
    edgeMap = brainreg.addEdgeMap(rescale(dataout));
    imagesc(edgeMap); colormap("gray")
end

if nargout > 0
    dataOut = dataout;
end
end
