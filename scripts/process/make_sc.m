%% SC matrix of the cortical pixels (pipeline rule scmat)
% Paths from sfc.paths (configs/paths.json). Takes the SC map of every source
% pixel off the area borders (ipind of cortex_index.mat, 2,712) and arranges the
% PD to the ipsilateral and contralateral target pixels (ipind; cpind) as the
% SC matrix. Writes scmat.mat: scMat (2,712 x 5,420), ipind, cpind.
% Source pixel 819 has no map of its own and takes the map of pixel 818
% (sind(819) = sind(818)); this was in the script before the pipeline.

P = sfc.paths();
%% make SC matrix
tpd = load(P.topview);
smask = load(P.knox_source_mask);
load(P.cortex_index,'ipind','cpind')
load(P.scmaps,'scmap','pixel_location')
source_mask = topview_project(smask.vol_bi,tpd,'mean')>0;
source_mask = source_mask(4:117,:);
maskind = find(rot90(source_mask));

scmap = sfc.imRot(scmap(4:117,:,:));
scM = sfc.imT(scmap);
clear sind
x = zeros(132,114);
for jj = 1:size(pixel_location,1)
    x(pixel_location(jj)) = jj;
end
pixMap = rot90(x(4:117,:));
sind = pixMap(ipind);
sind(819) = sind(818);
scMat = scM(sind,[ipind; cpind]);

save(P.scmat,'cpind','ipind','scMat')
