%% Figure S4 source data (L2): data/final/sfig4
% Pipeline rule sfig4; paths from sfc.paths (configs/paths.json). It writes
% the data drawn in Fig. S4b-g and the numbers the text cites with them, each
% file with a provenance sidecar <file>.json (sfc.write_manifest).
% make_sfig_4.m draws from these files. Panel a is a video frame.
%
%
% Files:
%   sfig4b_face_movement.mat   z-scored landmark distances and pupil, example session (b)
%   sfig4c_traces.csv          calcium and movement-predicted traces, example session (c)
%   sfig4d_cvr2_map.mat        mean cross-validated R2 map of the movement model (d)
%   sfig4e_fc.mat              group FC, full and movement-free (e)
%   sfig4f_r2.csv              each session's R2 of FC on SC, full and residual (f)
%   sfig4g_coupling.csv        target S-F coupling, full and residual, per pixel (g)
%   sfig4g_maps.mat            the two coupling maps as drawn (g)
%   sfig4_numbers.csv          the numbers the text cites, unrounded
%
% Lineage of the inputs (rules of the Snakefile; producer <- its inputs):
%   data/sessions/IMC-20240710-DA/M45-20231012-T002.mat   the example session (L4):
%       facepoint (DeepLabCut), pupil, and the traces tsf, tsp that the
%       legacy movement model (script_prepare_data.m, 2025-01-30) appended
%   data/interim/fcmat_spm.mat   make_fc_movement.m (rule fcmat_movement)
%       <- the 18 sessions of configs/movement_scans.csv, cortex_index.mat
%   data/interim/sc_fc_dist_spm.mat   cal_sfc_full_vs_res.m (rule
%       sc_fc_dist_spm) <- fcmat_spm.mat, scmat.mat
%   data/interim/cortex_index.mat   make_cortex_parcellation.m
% Panel f's test is the paired t-test the legend names, two-sided; the old
% make_sfig_4.m ran it one-sided ('tail','right'), kept as p_one_sided.

P = sfc.paths();
outDir = fileparts(P.sfig4_numbers);
if ~exist(outDir,'dir'), mkdir(outDir); end
me = 'scripts/process/export_sfig_4.m';
num17 = @(x) compose("%.17g",x);   % write doubles so that they read back exactly
made = @(paths,scripts) table(reshape(string(paths),[],1),reshape(string(scripts),[],1),'VariableNames',{'path','made_by'});   % a char path is one input
I = load(P.cortex_index,'ipind','cpind','ipbar','cpbar','edgeMap');

%% b-c: the example session, as the old make_sfig_4.m
fEx = P.movement_example;
X = load(fEx,'facepoint','pupil','tsf','tsp');
x = X.facepoint(:,2:3:40);
y = X.facepoint(:,3:3:40);
p = X.facepoint(:,4:3:40);
for jj = 1:size(x,2); x(:,jj) = sfc.smthtrace(x(:,jj),30); end
for jj = 1:size(y,2); y(:,jj) = sfc.smthtrace(y(:,jj),30); end
x(p<=0.5) = nan;
y(p<=0.5) = nan;
x = fillmissing(x,"makima");
y = fillmissing(y,"makima");
nPair = size(x,2)*(size(x,2)-1)/2;
pdx = zeros(12000,nPair); pdy = pdx;
for kk = 1:12000
    pdx(kk,:) = pdist(x(kk,:)');
    pdy(kk,:) = pdist(y(kk,:)');
end
pdd = sqrt(pdx.^2 + pdy.^2);
pdd = zscore(pdd,0,1);
pupil_diameter = X.pupil.smoothDiameter(:);
fb = P.sfig4_movement;
save(fb,'pdd','pupil_diameter')
sfc.write_manifest(fb,'producer',me,'inputs',made(fEx,""), ...
    'is',"Fig. S4b: orofacial movement of the example session (M45-20231012-T002): z-scored distance of each pair of the 12 tracked landmarks, and the pupil diameter", ...
    'legend',struct('pdd',"12,000 frames x 66 landmark pairs; landmarks smoothed (30 frames), points with likelihood <= 0.5 filled (makima), then z-scored per pair; drawn as a raster, 0-3", ...
    'pupil_diameter',"smoothed pupil diameter (pixels), drawn in red as 78 * (1 - diameter / max)"));

tsf = detrend(X.tsf);
tsp = detrend(X.tsp);
frames = (1501:2000)';
traces = table(frames,num17(tsf(frames,1)),num17(tsf(frames,2)),num17(tsp(frames,1)),num17(tsp(frames,2)), ...
    'VariableNames',{'frame','calcium_1','calcium_2','predicted_1','predicted_2'});
fc = P.sfig4_traces;
writetable(traces,fc)
sfc.write_manifest(fc,'producer',me,'inputs',made(fEx,""), ...
    'is',"Fig. S4c: calcium activity of two ROIs of the example session and the activity predicted from orofacial movements, frames 1501-2000", ...
    'legend',struct('frame',"frame of the session (5 Hz)",'calcium_1',"dF/F of ROI 1 (tsf), linearly detrended over the session", ...
    'calcium_2',"ROI 2",'predicted_1',"movement-predicted dF/F of ROI 1 (tsp), detrended (red)",'predicted_2',"ROI 2"));

%% d: the cross-validated R2 map, mean over sessions
M = load(P.fcmat_spm,'r2map','scans');
cvr2_map = mean(M.r2map,3,'omitnan');
cvr2_map(logical(I.edgeMap)) = nan;
fd = P.sfig4_cvr2;
save(fd,'cvr2_map')
sfc.write_manifest(fd,'producer',me,'inputs',made({P.fcmat_spm;P.cortex_index},["scripts/process/make_fc_movement.m";"scripts/process/make_cortex_parcellation.m"]), ...
    'is',"Fig. S4d: cross-validated R2 of the ridge model of orofacial movements and pupil, mean over the 18 sessions", ...
    'legend',struct('cvr2_map',"114 x 114; area borders NaN; colour range 0-0.3"));

%% e: group FC, full and movement-free
F = load(P.fcmat_spm,'fcMat','fcMatx');
fc_full = mean(F.fcMat,3,'omitnan');
fc_residual = mean(F.fcMatx,3,'omitnan');
fc_difference = mean(F.fcMatx-F.fcMat,3,'omitnan');   % as the old script drew it
% Not fc_residual - fc_full: the two differ where a session has a value in
% only one of the two stacks (first run, 2026-11-08). Printed for the record.
gap = abs(fc_difference-(fc_residual-fc_full));
fprintf('e: mean of differences vs difference of means: max |gap| %.3g; NaN in one only: %d of %d connections\n', ...
    max(gap,[],'all'),nnz(isnan(fc_difference)~=isnan(fc_residual-fc_full)),numel(gap));
clear F gap
fe = P.sfig4_fc;
save(fe,'fc_full','fc_residual','fc_difference','-v7.3')
sfc.write_manifest(fe,'producer',me,'inputs',made(P.fcmat_spm,"scripts/process/make_fc_movement.m"), ...
    'is',"Fig. S4e: group FC of the 18 sessions from the full corrected signal and from its residual after the movement model, and their difference", ...
    'legend',struct('fc_full',"2,712 x 5,420, mean over sessions; 0-1",'fc_residual',"the same, residual signal; 0-1", ...
    'fc_difference',"mean over sessions of residual minus full FC, as drawn (-0.1 to 0.1)"));

%% f: each session's R2, full and residual
S = load(P.sc_fc_dist_spm,'r2full','r2res','n_full','n_res','target_dist_full','target_dist_res');
r2 = table(M.scans(:),num17(S.r2full(:)),num17(S.r2res(:)),S.n_full(:),S.n_res(:), ...
    'VariableNames',{'scan','r2_full','r2_residual','n_full','n_residual'});
ff = P.sfig4_r2;
writetable(r2,ff)
sfc.write_manifest(ff,'producer',me,'inputs',made({P.sc_fc_dist_spm;P.fcmat_spm},["scripts/process/cal_sfc_full_vs_res.m";"scripts/process/make_fc_movement.m"]), ...
    'is',"Fig. S4f: each session's R2 of the linear fit of its FC on log10 SC, full and movement-free", ...
    'legend',struct('scan',"session (mouse-trial)",'r2_full',"adjusted R2, full FC (since 2026-11-12; the published panel drew the ordinary R2)", ...
    'r2_residual',"adjusted R2, residual FC",'n_full',"connections in the fit, full FC",'n_residual',"connections in the fit, residual FC"));

%% g: target S-F coupling, full and residual
pixel = double([I.ipind(:); I.cpind(:)]);
coupling = table(pixel,double([I.ipbar(:); I.cpbar(:)]),num17(1-S.target_dist_full(:)),num17(1-S.target_dist_res(:)), ...
    'VariableNames',{'pixel','area_index','coupling_full','coupling_residual'});
fg = P.sfig4_coupling;
writetable(coupling,fg)
maps = nan(114,114,2);
for k = 1:2
    v = {S.target_dist_full,S.target_dist_res};
    im = zeros(114); im(pixel) = 1 - v{k}(:);   % as sfc.map2brain
    im = rot90(im,-1); im(im==0) = nan;
    maps(:,:,k) = im;
end
map_label = ["full","residual"];
fgm = P.sfig4_maps;
save(fgm,'maps','map_label')
sfc.write_manifest(fg,'producer',me,'inputs',made({P.sc_fc_dist_spm;P.cortex_index},["scripts/process/cal_sfc_full_vs_res.m";"scripts/process/make_cortex_parcellation.m"]), ...
    'is',"Fig. S4g: target S-F coupling of the 5,420 pixels from the group FC, full and movement-free (the scatter)", ...
    'legend',struct('pixel',"linear index (ipind, then cpind)",'area_index',"area (1-26), the colour of each point", ...
    'coupling_full',"1 - S-F distance, full FC (y)",'coupling_residual',"1 - S-F distance, residual FC (x)"));
sfc.write_manifest(fgm,'producer',me,'inputs',made(fg,string(me)), ...
    'is',"Fig. S4g: the two coupling maps as drawn",'legend',struct('maps',"114 x 114 x 2 (full, residual); colour range 0.4-1",'map_label',"name of each map"));

%% numbers cited
d = S.r2res - S.r2full;
[~,pT,~,st] = ttest(S.r2res,S.r2full);
[~,pOne] = ttest(S.r2res,S.r2full,'tail','right');
cf = 1 - S.target_dist_full(:); cr = 1 - S.target_dist_res(:);
whereR = "Results, Fig. S4 paragraph ('Recent studies...')";   % the supplement (v5) no longer cites these numbers
rows = [ ...
    "n_scans","f",whereR+"; legend S4f","n = 18 scans",num17(numel(d)),"data/final/sfig4/sfig4f_r2.csv","sessions"; ...
    "delta_r2_mean","f",whereR,"mean ΔR2 = 0.0241",num17(mean(d)),"data/final/sfig4/sfig4f_r2.csv","mean of r2_residual - r2_full"; ...
    "delta_r2_sd","f","not cited","",num17(std(d)),"data/final/sfig4/sfig4f_r2.csv","its SD"; ...
    "p_paired","f",whereR+"; legend S4f","p < 0.001",num17(pT),"data/final/sfig4/sfig4f_r2.csv","paired t-test, two-sided"; ...
    "t_paired","f","not cited","",num17(st.tstat),"data/final/sfig4/sfig4f_r2.csv","its t (df 17)"; ...
    "p_one_sided","f","not cited","",num17(pOne),"data/final/sfig4/sfig4f_r2.csv","the old make_sfig_4.m test: paired, one-sided (residual > full)"; ...
    "r_maps","g",whereR,"Pearson r = 0.98",num17(corr(cf,cr)),"data/final/sfig4/sfig4g_coupling.csv","Pearson r of the full and residual coupling over the 5,420 pixels"; ...
    "r_maps_panel","g","Fig. S4g (panel text, revised 2026-11-09)","Pearson r = 0.9798",num17(corr(cf,cr)),"data/final/sfig4/sfig4g_coupling.csv","r_maps as the panel prints it (submitted: 0.99)"; ...
    "median_delta_r","g",whereR,"median Δr = 0.0156",num17(median(cr-cf)),"data/final/sfig4/sfig4g_coupling.csv","median of coupling_residual - coupling_full"];
numbers = array2table(rows,'VariableNames',{'id','panel','cited_in','printed','value','source','what'});
fN = P.sfig4_numbers;
writetable(numbers,fN)
sfc.write_manifest(fN,'producer',me,'inputs',made({ff;fg},[string(me);string(me)]), ...
    'is',"Numbers cited with Fig. S4, unrounded, with where they are cited and as printed", ...
    'legend',struct('id',"name of the number",'panel',"panel it belongs to", ...
    'cited_in',"where the manuscript and the supplement cite it",'printed',"as printed", ...
    'value',"the value, unrounded",'source',"file it is computed from",'what',"how it is computed"));
disp(numbers(:,{'id','printed','value'}))
