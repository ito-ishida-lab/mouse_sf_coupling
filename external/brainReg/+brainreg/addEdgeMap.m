function imout = addEdgeMap(imin, CCFd, edgeVal)
% add CCF edgemap onto imaging data
% it replaces the edge pixels of the image with the maximum value or edgeVal
% imin: input image, can be a 2D image or a 3D movie

nd = ndims(imin);

if ~exist('edgeVal','var')
    edgeVal = quantile(imin(1:min(numel(imin),1e6)),0.99);
end

if nd == 2

[d1,d2] = size(imin);
% if no edge map is provided, load the default CCF edge map
if ~exist('CCFd','var') || isempty(CCFd)
    CCFd = getCCFdata;
    edgeMap = imresize(CCFd.edgeMapSP,[d1,d2],"nearest");
    % edgeMap = imresize(CCFd.edgeMap,[d1,d2],"nearest");
else
    edgeMap = imresize(CCFd.edgeMap,[d1,d2],"nearest");
end

edgeMap = double(edgeMap);
edges = edgeMap == 1;
edgeMap(~edges) = imin(~edges);
edgeMap(edges) = edgeVal;

if nargout == 0; imv(edgeMap); else; imout = edgeMap; end

else

    [d1,d2,~] = size(imin);
    % if no edge map is provided, load the default CCF edge map
if ~exist('CCFd','var') || isempty(CCFd)
    CCFd = getCCFdata;
end
    
edgeMap = imresize(CCFd.edgeMapSP,[d1,d2],"nearest");

Min = imT(imin);
edgeMap = double(edgeMap);
edges = edgeMap == 1;
Min(:,edges) = edgeVal;
Min = imT(Min);

if nargout == 0; prev(Min); else; imout = Min; end

end
    
end
