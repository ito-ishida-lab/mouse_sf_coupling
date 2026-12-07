%% Virtual-injection SC maps of every topview source pixel (pipeline rule scmaps)
% Paths from sfc.paths (configs/paths.json). For each of the 3,518 source
% pixels of the right-hemisphere topview, a virtual injection along the
% pixel's cortical streamline (Gaussian, sigma 10 voxels = 100 um, normalized)
% is passed through the Knox et al. (2018) model, and the predicted projection
% density is summed along the streamlines of the topview. Writes scmaps.mat:
%   scmap        PD maps (132 x 114 x 3,518); 0 set to NaN; pixels (52,45) and
%                (52,70) copy the pixel below
%   scmap_edge   the same with the area borders NaN
%   pixel_location, pixel_x, pixel_y  each source pixel in the 132 x 114 frame
%   gaus, density, sigma, tp_mode     the injection kernel and projection mode

P = sfc.paths();
%% generate virtual projection density maps
tpd = load(P.topview);
load(P.knox_nodes,'nodes');
load(P.knox_weights,'weights')
smask = load(P.knox_source_mask);
tmask = load(P.knox_target_mask);

sigma = 10; % 10 pix = 100 um
gaus = @(x,sig)exp(-(((x).^2)/(2*sig.^2)));
% density = @(path, sigma) gaus(0:length(path)-1, sigma);
density = @(path, sig) gaus(-length(path):2:length(path)-1, sigma);
tp_mode = 'sum'; % 'mean' or 'sum'

source_flatmap = double(rot90(tpd.lookupView,-1))+1;
source_mask = topview_project(smask.vol_bi,tpd,'mean')>0;
source_flatmap = source_mask.*source_flatmap;
% souce_ind contain pixels on the cortex top view projection
source_ind = source_flatmap(source_flatmap~=0);


scmap = zeros([size(source_flatmap,1),size(source_flatmap,2),length(source_ind)]);
pixel_location = zeros(length(source_ind),1);

%%
for jj = 1:length(source_ind)
    idx = source_ind(jj);
    pixel_location(jj) = find(source_flatmap==idx);
    % get the corresponding paths within the cortex for each pixel
    path_index = tpd.paths(:,idx)+1;
    path_index(path_index == 1) = [];
    % use the median as the injection site
    %inject_density = gaus(0:length(path_index)-1,30);
    inject_density = density(path_index,10);
    inject_density = inject_density/sum(inject_density); % normalized kernal density
    inject_mask = zeros(tpd.sizes);
    % get the mask of injection site
    inject_mask(path_index) = inject_density;
    inject_mask = permute(inject_mask,[3,2,1]);
    %inject_mask = flip(inject_mask,3);
    ijmsk = inject_mask(smask.ind);
    
    % get the weight of connectivity regarding the injection site
    nw = ijmsk*weights*nodes;
    nw_vol = zeros(tmask.shape);
    nw_vol(tmask.ind) = nw;
    
    % project the volume data back to topview mask
    flat_map = topview_project(nw_vol,tpd,tp_mode);
    
    scmap(:,:,jj) = flat_map;
    
    if mod(jj,1000) == 0
        fprintf('complete %d/%d\n',jj,length(source_ind))
    end
end

%% post process the projection density maps

scmap(52,70,:) = scmap(53,70,:);
scmap(52,45,:) = scmap(53,45,:); % fill nan
scmap(scmap==0) = nan;

%% add edge mask to the projection density maps
scmap_edge = scmap;
for i = 1:size(scmap,3)
    im = scmap(:,:,i);
    im(tpd.edgeMap) = nan;
    scmap_edge(:,:,i) = im;
end
[pixel_y, pixel_x] = ind2sub(size(im),pixel_location);
%% save the projection density maps
save(P.scmaps,'scmap','scmap_edge','pixel_location','pixel_x','pixel_y','gaus','density','sigma','tp_mode')
