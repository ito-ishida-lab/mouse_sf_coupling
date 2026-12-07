% Supplementary figure 5: coverage, robustness and the gene associations under the spatial null
%
% Panels a-b draw from Table S1 (data/final/table_s1_source_data.xlsx), panels
% c-e from data/final/sfig5 (scripts/process/export_sfig_5.m); all save to
% figures/rebuilt/sfig5 (2026-11-08). The numbers are in
% sfig5_numbers.csv; tests/validation_sfig_5.m checks them. Panel c is Fig. 4h
% with x = sign(r) * |adjusted R2| as in the article (files ending _r2_adjusted);
% d puts the spatial p on y. The script also drew c and d with x = sign(r) *
% the ordinary R2 (2026-11-17), which the article does not use; commented out.

%% get the paths
sfc.get_paths;
figDir = fullfile('figures','rebuilt','sfig5');
if ~exist(figDir,'dir'), mkdir(figDir); end
% Axes in the submitted style (2026-11-24); the figure is new in the revision, so the
% gene panels c-e take Fig. 4h's submitted axes (15 pt, axis 1 pt, ticks in, x ticks -0.8:0.4:0.8),
% and a-b keep their 10 pt and short ticks (dense labels) with the ticks turned in
axops = sfc.axops_submitted(15,1);

%% Source data: Table S1 (scripts/process/export_table_s1.m)
% Fig. S5a and S5b are drawn from the Table S1 workbook, so the figure and the
% table cannot disagree. The rows are Fig. 4a-g, then Fig. 6f (TransBrain-
% translated human S-F R2 against mouse S-F R2, 21 areas). Set include6f to
% false to draw Fig. 4a-g only.
include6f = true;
tableS1 = fullfile(workpath.resfld,'table_s1_source_data.xlsx');
readS1 = @(sheet) readtable(tableS1,'Sheet',sheet,'TextType','string','VariableNamingRule','preserve');
values15 = readS1('values_by_area');
cov15 = readS1('coverage_FigS5a');
om15 = readS1('loro_FigS5b');
if ~include6f
    cov15 = cov15(cov15.panel~="6f",:);
    om15 = om15(om15.panel~="6f",:);
end
assert(isequal(cov15.panel,om15.panel),'Coverage and LORO rows differ');
pretty15 = dictionary("t1t2","T1w/T2w","oligodendrocyte_density","Oligodendrocyte density", ...
    "ei_neuron_ratio","E/I neuron ratio","psd95_intensity","PSD95 intensity", ...
    "sap102_density","SAP102 density","hierarchy_cc_iterated","Hierarchy score", ...
    "gene_pc1","Gene PC1","human_sf_r2_transbrain","Human S-F R2");
nPanel15 = height(cov15);
row6f = find(cov15.panel=="6f");   % empty when include6f is false

%% A: Coverage figure (Fig. S5a): one row per dataset, one column per area.
areas15 = values15(:,{'area_index','acronym','harris_module'});
nArea15 = height(areas15);
assert(isequal(string(cov15.Properties.VariableNames(4:end)),areas15.acronym'), ...
    'Coverage columns are not the 26 areas in order');
caseNames = ["available","use PTLp","missing data"];
faces = [0.00 0.45 0.70; 0.90 0.62 0.00; 1.00 1.00 1.00];
edges = [0.00 0.45 0.70; 0.90 0.62 0.00; 0.62 0.62 0.62];
marks = ["o","d","x"];
sizes = [46 52 34];
[~,grid15] = ismember(cov15{:,4:end},caseNames);
assert(all(grid15>0,'all'),'Unknown coverage status');
available = ismember(grid15,[1 2]);
assert(isequal(sum(available,2),cov15.n),'Drawn coverage differs from n');

% The left margin leaves room for the longest row label ("Oligodendrocyte
% density"); the per-area counts sit in an invisible axes just above the grid.
% Each row is 30 px tall, so the margins keep their size when a row is added.
rowPx = 30; bottomPx = 125; topPx = 95;
figH = bottomPx + rowPx*nPanel15 + topPx;
fig = plt.fig([580 figH]);
ax = axes(fig,'Position',[0.32 bottomPx/figH 0.59 rowPx*nPanel15/figH]); hold(ax,'on')
axTop = axes(fig,'Position',[0.32 (bottomPx+rowPx*nPanel15+2)/figH 0.59 26/figH]); hold(axTop,'on')
set(axTop,'Visible','off','XLim',[0.4 nArea15+0.6],'YLim',[0 1],'Clipping','off')
% Alternating background bands group the areas by Harris module, unlabelled.
[~,~,modIdx] = unique(areas15.harris_module,'stable');
bandGrey = [0.962 0.962 0.962; 1 1 1];
for m = 1:max(modIdx)
    cols = find(modIdx==m);
    starts = cols([true; diff(cols)>1]);
    stops = cols([diff(cols)>1; true]);
    for b = 1:numel(starts)
        patch(ax,[starts(b)-0.5 stops(b)+0.5 stops(b)+0.5 starts(b)-0.5], ...
            [0.4 0.4 nPanel15+0.6 nPanel15+0.6],bandGrey(mod(m,2)+1,:),'EdgeColor','none');
    end
end
% A thin line sets Fig. 6f apart from the Fig. 4 properties.
if ~isempty(row6f)
    plot(ax,[0.4 nArea15+0.6],(row6f-0.5)*[1 1],'-','Color',[0.55 0.55 0.55],'LineWidth',0.6)
end
for s = 1:numel(caseNames)
    [r,c] = find(grid15==s);
    if isempty(r), continue, end
    scatter(ax,c,r,sizes(s),'Marker',marks(s),'MarkerFaceColor',faces(s,:), ...
        'MarkerEdgeColor',edges(s,:),'LineWidth',1.1);
end
ops15 = sfc.axops_submitted(10,1);
ops15.box = 'off';
ops15.tickLength = [0.005 0.012];
ops15.layer = 'top';
ops15.xTick = 1:nArea15;
ops15.xTickLabel = areas15.acronym;
ops15.yTick = 1:nPanel15;
ops15.yTickLabel = pretty15(cov15.dataset);
ops15.xTickLabelRotation = 90;
ops15.xLim = [0.4 nArea15+0.6];
ops15.yLim = [0.4 nPanel15+0.6];
plt.setAx(ax,ops15);
set(ax,'YDir','reverse','TickLabelInterpreter','none','XAxisLocation','bottom')
for r = 1:nPanel15
    text(ax,nArea15+1.0,r,sprintf('n = %d',cov15.n(r)),'FontSize',10,'FontName','Arial', ...
        'VerticalAlignment','middle')
end
for c = 1:nArea15
    text(axTop,c,0.15,sprintf('%d',sum(available(:,c))),'FontSize',10,'FontName','Arial', ...
        'HorizontalAlignment','center','VerticalAlignment','middle','Color',[0.4 0.4 0.4])
end
text(axTop,nArea15+1.0,0.15,sprintf('of %d',nPanel15),'FontSize',10,'FontName','Arial', ...
    'Color',[0.4 0.4 0.4],'VerticalAlignment','middle')
lg = gobjects(1,numel(caseNames));
for s = 1:numel(caseNames)
    lg(s) = scatter(ax,NaN,NaN,sizes(s),'Marker',marks(s),'MarkerFaceColor',faces(s,:), ...
        'MarkerEdgeColor',edges(s,:),'LineWidth',1.1);
end
legend(ax,lg,caseNames,'Location','southoutside','Orientation','horizontal','Box','off','FontSize',10)

sfc.savepdf('fig4_sample_coverage',fig,figDir)

%% B: Omission figure (Fig. S5b): per dataset, the LORO whisker (min to max over
% single-area omissions) above, and the bootstrap box (+/- 1 se) with its 95%
% percentile whisker below. The right column names the most influential area.
loroColour = [0.00 0.45 0.70];
bootColour = [0.90 0.62 0.00];
rowPx = 170/7; bottomPx = 55; topPx = 25;
figH = bottomPx + rowPx*nPanel15 + topPx;
fig = plt.fig([760 figH]);
ax = axes(fig,'Position',[0.275 bottomPx/figH 0.505 rowPx*nPanel15/figH]); hold(ax,'on')
plot(ax,[0 0],[0.4 nPanel15+0.6],'-','Color',[0.80 0.80 0.80],'LineWidth',0.8)
if ~isempty(row6f)
    plot(ax,[-1 1],(row6f-0.5)*[1 1],'-','Color',[0.55 0.55 0.55],'LineWidth',0.6)
end
for k = 1:nPanel15
    r = om15(k,:);
    sfc.draw_glyph(ax,k-0.17,r.spearman_r,[],r.loro_min,r.loro_max,loroColour,0.115)
    sfc.draw_glyph(ax,k+0.17,r.spearman_r,r.bootstrap_se,r.bootstrap_ci95_lo, ...
        r.bootstrap_ci95_hi,bootColour,0.115)
end
ops15 = sfc.axops_submitted(10,1);
ops15.box = 'off';
ops15.tickLength = [0.008 0.012];
ops15.layer = 'top';
ops15.yTick = 1:nPanel15;
ops15.yTickLabel = pretty15(om15.dataset);
ops15.yLim = [0.4 nPanel15+0.6];
ops15.xLim = [-1 1];
plt.setAx(ax,ops15);
set(ax,'YDir','reverse','TickLabelInterpreter','none','FontSize',10)
xlabel(ax,'Spearman r','FontSize',10,'FontName','Arial')
text(ax,1.12,0.05,'Most Inf. Area','FontSize',10,'FontName','Arial','VerticalAlignment','middle')
for k = 1:nPanel15
    text(ax,1.12,k,om15.most_influential_area(k),'FontSize',10,'FontName','Arial', ...
        'VerticalAlignment','middle','Interpreter','none')
end
lg = gobjects(1,2);
lg(1) = plot(ax,NaN,NaN,'-','Color',loroColour,'LineWidth',6);
lg(2) = plot(ax,NaN,NaN,'-','Color',bootColour,'LineWidth',6);
legend(ax,lg,{'LORO','Bootstrap'},'Location','northeast','Box','off','FontSize',10)
sfc.savepdf('fig4_loro_boot',fig,figDir)

%% C-E: genes, uncorrected and spatial p
G = readtable(fullfile(workpath.resfld,'sfig5','sfig5cde_genes.csv'),'TextType','string');
nG = height(G);
hG = G.fdr==1;
G.named = G.named==1;   % the CSV holds 0 and 1
cm9 = plt.getcm(2);
panels9 = {G.p,"original"; G.p_spatial,"spatial"};
% Two x for c and d, as in Fig. 4h: sign(r) * ordinary R2 (G.x, j = 1; not in the
% article, so the loop below runs j = 2 only), and sign(r) * |adjusted R2| from
% fig4h_genes.csv (files ending _r2_adjusted), as the submitted panels drew
% it (absolute value since 2026-11-18; the 11-17 version signed the
% adjusted R2 without it, so a gene with a negative adjusted R2, 479 of 1,055,
% of the q < 0.05 genes only Trh, landed on the side opposite to its r).
Gh = readtable(fullfile(workpath.resfld,'fig4','fig4h_genes.csv'),'TextType','string');
[ok,at] = ismember(G.symbol,Gh.symbol);
assert(all(ok) && max(abs(Gh.r(at)-G.r))<=1e-12 && max(abs(sign(Gh.r(at)).*Gh.r2(at)-G.x))<=1e-12, ...
    'fig4h_genes.csv and sfig5cde_genes.csv disagree');
xs9 = {G.x,""; sign(G.r).*abs(Gh.r2_adjusted(at)),"_r2_adjusted"};
ylab = {'-log(uncorrected p)','-log(spatial p)'}; xlab = {'R^2','R^2'};
for k = 1:2
    yG = -log10(panels9{k,1});
%    for j = 1:2
    for j = 2   % the article's x, sign(r) * |adjusted R2| (j = 1, sign(r) * R2, is not in the article)
        xG = xs9{j,1};
        fh = plt.fig([350,380]);
        scatter(xG,yG,15,[0.6,0.6,0.6],"filled")
        hold on
        scatter(xG(hG),yG(hG),15,cm9(2,:),"filled")
        text(xG(hG),yG(hG),G.symbol(hG),"FontSize",5)
        xlim([-0.8,0.8])
        ylim([0,8])
        line([0,0],[0,8],'linestyle','--','color','k')
        hold off
        plt.setAx(gca,axops)
        box on
        xticks(-0.8:0.4:0.8)
        yticks(0:2:8)   % ticks as submitted, set so the exported file keeps them (2026-11-24)
        xlabel(xlab{j}); ylabel(ylab{k})
        sfc.savepdf(char("fig4_genes_"+panels9{k,2}+xs9{j,2}),fh,figDir)
    end
end

% Original against spatial p, one point per gene (-log10 scale). Dashed: each
% analysis's BH threshold (vertical: original; horizontal: spatial, top-ranked
% gene). Dotted: identity. Both p test the same r, over the areas where the
% gene has a value (since 2026-11-11; until then the original p used the
% zero-filled r of the published analysis).
cPos = [204 51 17]/255; cNeg = [0 119 187]/255;
thrA = max(G.p(hG));
xo = -log10(G.p); ys = -log10(G.p_spatial);
lim = ceil(max([xo; ys; -log10(0.05/nG)]))+0.5;
fh = plt.fig([330,330]);
hold on
plot([0 lim],[0 lim],':','Color',[0.3 0.3 0.3],'LineWidth',1)
xline(-log10(thrA),'--','Color',[0.3 0.3 0.3],'LineWidth',1)
yline(-log10(0.05/nG),'--','Color',[0.3 0.3 0.3],'LineWidth',1)
scatter(xo(~hG),ys(~hG),12,[0.75 0.75 0.75],'filled')
scatter(xo(hG & G.r>0),ys(hG & G.r>0),14,cPos,'filled')
scatter(xo(hG & G.r<0),ys(hG & G.r<0),14,cNeg,'filled')
text(xo(G.named),ys(G.named),G.symbol(G.named),'FontSize',7)
hold off
xlim([0 lim]); ylim([0 lim])
plt.setAx(gca,axops)
xlabel('-log(uncorrected p)'); ylabel('-log(spatial p)')
sfc.savepdf('fig4_genes_p_compare',fh,figDir)

