% Main figure 5: S-F coupling and the cell-type maps of the ABC atlas
%
% Panels c-e draw only from the source data in data/final/fig5, written by
% scripts/process/export_fig_5.m, and save to figures/rebuilt/fig5
% (2026-11-08). The numbers cited with the figure are in fig5_numbers.csv;
% tests/validation_fig_5.m checks them. The maps and statistics come from the
% rebuild of 2026-10-19: exact
% neurotransmitter categories, explicit mirror, Pearson r as published, and
% since 2026-11-08 the spatial p of each r (user: "Add spatial p values for
% 5d"). Panels a-b are redrawn from the ABC atlas metadata (Yao et al., 2023),
% outside the project; their old sections are in make_fig_5_ab.m, unrun.

%% get path
sfc.get_paths;
src = fullfile(workpath.resfld,'fig5');
figDir = fullfile('figures','rebuilt','fig5');
if ~exist(figDir,'dir'), mkdir(figDir); end
axops = plt.setAx();

%% C: example cell-type maps (Zhuang, 'sum'), drawn as published
% Each map plus its left-right flip, NaN counted as 0, area edges blank
% (export_fig_5.m). Zhuang measured one hemisphere, so each pixel shows the
% measured value plus z(0), the z-score of an empty pixel: the colours sit
% lower than the analysed maps by that constant (0.2-1.0), which changes no
% statistic.
C = load(fullfile(src,'fig5c_maps.mat'),'maps','label');
panels = {1:3,'cell_class_top3.png'; 4:6,'cell_subclass_top3.png'; 7:9,'cell_neurotransmitter_top3.png'};
for k = 1:size(panels,1)
    plt.montage(C.maps,'index',panels{k,1},'layout',[1,3,0,0.2],'cm',plasma,'clim',[-1,3])
    colorbar off
    sfc.savepng(panels{k,2},gcf,figDir)
end

%% D: S-F coupling against the cell-type maps (Zhuang, 'sum')
% Pearson r over the 2712 imaged target pixels, as published; the top 30 by
% |r|. Spatial p: 20,000 Moran surrogates of the coupling map (fig5d_celltype_coupling.csv).
T = readtable(fullfile(src,'fig5d_celltype_coupling.csv'),'TextType','string');
T = sortrows(T,'rank_abs_r');
sorted_r = abs(T.pearson_r);
[~,sorted_id] = ismember(T.level,["class","subclass","neurotransmitter"]);
sorted_label = T.label;
fprintf('Fig. 5d, top 30 of %d maps: cell type | Pearson r | spatial p | q\n',height(T));
for kk = 1:30
    fprintf('  %-32s %+.3f %.4f %.3f\n',sorted_label(kk),T.pearson_r(kk),T.p_spatial(kk),T.q_spatial(kk));
end

%% plot the top 30 results with the spatial p beside each bar, as published
cm = plt.getcm(3);
%for withP = [false true]
for withP = true   % as published (the bars without the p, cell_type_corr, are not in the article)
    figure('Position', [100, 100, 400, 600]);
    hold on
    for kk = 1:30
        barh(kk, sorted_r(kk), 'FaceColor', cm(sorted_id(kk),:),'EdgeAlpha',0);
    end
    yticks(1:30);
    yticklabels(sorted_label(1:30));
    % 12 pt and axis 1 pt as the legacy script set them; ticks in, MATLAB's default, as submitted
    % (out until 2026-11-24)
    set(gca, 'Fontsize', 12,'YDir','reverse','lineWidth',1,'TickDir','in','TickLength',[0.01 0.025]);
    if withP
        % 4 decimals since 2026-11-11 (figures print p = 0.xxxx; text uses p < 0.05 etc.)
        text(sorted_r(1:30)+0.005,1:30,compose("%.4f",T.p_spatial(1:30)),'FontSize',8,'VerticalAlignment','middle')
        name = 'cell_type_corr_spatial_p.pdf';
    else
        name = 'cell_type_corr.pdf';
    end
    xlabel({'Spatial correlation','with S-F coupling'})
    plt.save(gcf,fullfile(figDir,replace(name,'.pdf','.png')))   % PNG only here (as run: PDF, PNG and .fig)
end

%% E: ridge model predicting S-F coupling from all cell-type maps (Zhuang, 'sum')
% Leave-one-area-out over the 26 imaged areas, lambda chosen by the published
% metric (squared correlation of held-out predictions); its p against 1000
% Moran surrogates of coupling is in fig5_numbers.csv (cal_celltype_coupling.m).
R = load(fullfile(src,'fig5e_ridge.mat'));

%% Visualize the predicted vs actual values
plt.im(R.map_prediction,'clim',[-5,5],'cm',kindlmann); colorbar off;
plt.save(gcf,fullfile(figDir,'cell_type_ridge_prediction.png'),'dpi',600)
plt.im(R.map_coupling,'clim',[-3,3],'cm',kindlmann); colorbar off;
plt.save(gcf,fullfile(figDir,'cell_type_y.png'),'dpi',600)

%% Sort the weights of the model refitted on all pixels
[sorted_weights, sort_idx] = sort(R.weights, 'ascend');
[~,sorted_id] = ismember(R.weight_level(sort_idx),["class","subclass","neurotransmitter"]);
clean_labels = strrep(R.weight_label(sort_idx), '_', ' ');

% Bar order of the panel, which has no tick labels (user, 2026-11-11: "export
% the sorted list of class name by weight in fig.5e"): bar 1 is the leftmost,
% most negative weight.
W = table((1:numel(sorted_weights))', clean_labels(:), R.weight_level(sort_idx(:)), sorted_weights(:), ...
    'VariableNames', {'bar','label','level','weight'});
writetable(W, fullfile(figDir,'cell_type_ridge_weights_order.csv'))
fprintf('Fig. 5e bar order (%d bars, lambda %g): bar | weight | level | cell type\n', height(W), R.lambda);
for kk = 1:height(W)
    fprintf('  %3d %+.6f %-16s %s\n', W.bar(kk), W.weight(kk), W.level(kk), W.label(kk));
end

%% Create the figure
figure('Position', [100, 100, 700, 300], 'Color', 'w');
b = bar(sorted_weights, 'EdgeColor', 'none', 'BarWidth', 0.8);
cm = plt.getcm(3); % one colour per level: class, subclass, neurotransmitter
b.FaceColor = 'flat';
for i = 1:length(sorted_weights)
    b.CData(i,:) = cm(sorted_id(i),:);
end
hold on;
%xline(0, 'k-', 'LineWidth', 1); % Add a solid black line at zero
%xticks(1:length(clean_labels));
%xticklabels(clean_labels);
% x labelled with the bar numbers, as submitted (2026-11-24; blank from 2026-10-20 to
% 2026-11-24): bar k is row k of cell_type_ridge_weights_order.csv
% Axes as submitted (2026-11-24): the legacy script set 12 pt and left MATLAB's
% axis 0.5 pt and ticks in
plt.setAx(gca,sfc.axops_submitted(12,0.5))
xticks(0:20:100); yticks(-1.5:0.5:1)   % as submitted, set so the export keeps them
%set(gca, 'FontSize', 6, 'FontName', 'Arial', 'TickDir', 'out');
box off;
xlabel('Predictor #'); ylabel('Ridge regression weight')
plt.save(gcf,fullfile(figDir,'cell_type_ridge_weights.png'))   % PNG only here (as run: PDF, PNG and .fig)
