% Main figure 4: S-F coupling against cortical properties (a-g) and genes (h)
%
% Revised for the revision (2026-10-17). Corrections to the published script:
%   - Panels a-g read the per-area values table, built by name from the raw
%     sources by cal_coupling_phenotype_inputs.m. The published
%     script re-parsed each source by position and renamed area 25 from VISrl
%     to PTLp for every later panel. Panel f inherited the rename, but the
%     hierarchy sheet stores VISrl under its current name, so VISrl was lost.
%   - Panel f includes VISrl: n = 25, r = 0.14 (published n = 24, r = 0.16).
%   - Area 25 is labelled VISrl in every panel. Sources on the older atlas
%     (T1w/T2w, cell densities, synaptic markers, genes) give it PTLp's value.
%   - n, Spearman r, the uncorrected p, the adjusted R2 of the linear fit
%     (negative for panel f) and the FDR q of each panel are in
%     fig4_numbers.csv (export_fig_4.m); the spatial p and q of the Moran null
%     in Table S3.
%     tests/validation_fig_4.m checks them.
%   - Panel h: uncorrected p, BH across genes. The spatial version belongs in
%     a supplementary figure. Its gene areas are matched by name instead of a
%     hardcoded removal; validation_fig_4 checks the published panel against
%     the published analysis recomputed.
%   - Panel h's x-axis is sign(r) * |adjusted R2|, as in the article (which
%     labels it R2) and the submitted panel. The script also drew sign(r) *
%     the ordinary R2 (user, 2026-11-08), which the article does not use; that
%     code is commented out in section H.
%   - Panel h scores each gene on the areas where it has a value
%     (2026-11-11). The
%     published analysis set a missing value to 0 before ranking; 27 genes
%     have one, and 73 genes are at q < 0.05 instead of 74 (Mapk3 left).

%% get path
% Draws only from the source data in data/final/fig4 and data/final/shared,
% written by scripts/process/export_fig_4.m and export_connectivity.m, and
% saves the panels to figures/rebuilt/fig4 (2026-11-08). The
% statistics are in fig4_numbers.csv; the spatial p and q in Table S3.
sfc.get_paths;
src = fullfile(workpath.resfld,'fig4');
shared = fullfile(workpath.resfld,'shared');
figDir = fullfile('figures','rebuilt','fig4');
if ~exist(figDir,'dir'), mkdir(figDir); end
% Axes as submitted (2026-11-24): a-g 16 pt, axis 1.5 pt, ticks in (legacy .fig files)
axops = sfc.axops_submitted(16,1.5);

%% S-F coupling and the per-area values of the seven properties
C = load(fullfile(shared,'cortex_areas.mat'),'area_color');
V = readtable(fullfile(src,'fig4ag_values.csv'),'TextType','string');
sf_coupling = V.sf_coupling;

panels = table(["a";"b";"c";"d";"e";"f";"g"], ...
    ["t1t2";"oligodendrocyte_density";"ei_neuron_ratio";"psd95_intensity"; ...
     "sap102_density";"hierarchy_cc_iterated";"gene_pc1"], ...
    ["scfc_dist_vs_t1t2w";"scfc_dist_vs_oligo_density";"scfc_dist_vs_ext_inhib_ratio"; ...
     "scfc_dist_vs_PSD95_intensity";"scfc_dist_vs_SAP102_density"; ...
     "scfc_dist_vs_hierarchy_score_cciter";"scfc_dist_vs_brain_gene_pc1"], ...
    'VariableNames',{'panel','phenotype','file'});

%% A-G: S-F coupling against each property
% tick values of the submitted panels (legacy .fig files; 2026-11-24)
yt = struct('a',0.8:0.1:1.1,'b',20000:10000:40000,'c',6:2:12,'d',13000:1000:16000,'e',40:10:70, ...
    'f',[-0.4 -0.2 0 0.2],'g',[-0.4 -0.2 0 0.2 0.4]);   % literal: the colon puts 0 at 5.6e-17
% Style of the previous submission restored (2026-11-16): the 2025 ezPlot drew
% opaque markers, a pure red fit line of width 2.5 and limited the axes to
% the data range (axis tight) with axis square in a 300 px figure; the
% current ezPlot pads the limits to round numbers, draws 80% opaque markers
% and a dark red line of width 2.
% The fit line is drawn here as the old ezPlot drew it (2026-11-17, user: 4d
% and 4e still differed): least squares on the areas with a value, drawn
% from the lowest to the highest S-F coupling of all 26 areas, because the
% old script passed every area (NaN where the property has none); the axes
% then fit the points and the line. Where a property lacks the extreme
% areas (4d and 4e: 16 areas, 0.63-0.86) the line and the x-axis still span
% 0.54-0.87.
ylab = struct('a','T1w/T2w','b','Oligo. density','c','E/I neuron ratio','d','PSD95 intensity', 'e','SAP102 density','f','Hierarchy score','g','Gene-expression PC1');
for k = 1:height(panels)
    y = V.(panels.phenotype(k));
    ok = isfinite(y);
    mdl = fitlm(sf_coupling(ok),y(ok));
    xr = linspace(min(sf_coupling),max(sf_coupling),100)';
    yr = predict(mdl,xr);

    % The version with area labels (as run for the article, also one without, _nolabel).
    for showLabel = true
        clear ops
        ops.sz = 56;
        ops.fitLine = false; % drawn below
        ops.corrType = 'none';
        ops.fontSize = 16;
        ops.cm = C.area_color(ok,:);
        ops.faceAlpha = 1;
        ops.fig = plt.fig(300);
        plt.scatter(sf_coupling(ok),y(ok),ops);
        hold on
        plot(xr,yr,'r-','LineWidth',2.5)
        if showLabel
            text(sf_coupling(ok),y(ok),V.acronym(ok),"FontSize",8)
            name = panels.file(k);
        else
            name = panels.file(k) + "_nolabel";
        end
        hold off
        plt.setAx(gca,axops)
        % after setAx, whose axisMode 'normal' would undo axis square
        xlim([xr(1) xr(end)]); ylim([min([y(ok);yr]) max([y(ok);yr])]); axis square
        xticks(0.6:0.1:0.8); yticks(yt.(panels.panel(k)))   % ticks as submitted, set so the exported file keeps them (2026-11-24)
        xlabel({'S-F coupling',''}); ylabel(ylab.(panels.panel(k)))   % the empty line keeps the label inside the exported image (4b)
        sfc.savepdf(char(name),gcf,figDir)
    end
end

%% H: individual gene analysis (genes with q < 0.05 in red; x: sign(r) * |adjusted R2|)
Gn = readtable(fullfile(src,'fig4h_genes.csv'),'TextType','string');
r = Gn.r; pval = Gn.p; r2_gene = Gn.r2; h = Gn.fdr==1;
% Axes as submitted (2026-11-24): 15 pt, axis 1 pt, box on, ticks in, x ticks -0.8:0.4:0.8,
% as the legacy script set them
axops = sfc.axops_submitted(15,1);

% x = sign(r) * the ordinary R2 (2026-11-08): not in the article, so the lines that
% draw it are commented out (the version with gene labels; as run for the article,
% also one without, _nolabel).
%cm = [0.6 0.6 0.6; TolCM(5,:)/255];   % q < 0.05 in [204 51 17], as the previous submission (user, 2026-11-19; the current ezPlot's getcm(2) is pink)
%for showLabel = true
%    fh = plt.fig([350,380]);
%    scatter(sign(r).*r2_gene,-log10(pval),15,[0.6,0.6,0.6],"filled")
%    hold on
%    scatter(sign(r(h)).*r2_gene(h),-log10(pval(h)),15,cm(2,:),"filled")
%    if showLabel
%        text(sign(r(h)).*r2_gene(h),-log10(pval(h)),Gn.symbol(h),"FontSize",5)
%        name = 'scfc_dist_vs_genes_volcano';
%    else
%        name = 'scfc_dist_vs_genes_volcano_nolabel';
%    end
%    xlim([-0.8,0.8])
%    ylim([0,8])
%    line([0,0],[0,8],'linestyle','--','color',[0.8 0.8 0.8])   % light grey, as the previous submission
%    hold off
%    plt.setAx(gca,axops)
%    box on
%    xticks(-0.8:0.4:0.8)
%    yticks(0:2:8)   % ticks as submitted, set so the exported file keeps them (2026-11-24)
%    xlabel('R^2'); ylabel('-log(p)')
%    sfc.savepdf(name,fh,figDir)
%end

% The x of the article and of the submitted panel (drawn again 2026-11-17):
% sign(r) * |adjusted R2|. The absolute value is taken
% as in the submitted version (2026-11-18; the 11-17 version signed the
% adjusted R2 without it, so Trh, adjusted R2 -0.013, landed right of zero).
% A gene with a negative adjusted R2 (479 of 1,055) is drawn at the size of
% that negative value, on the side of its r.
% The version with gene labels (as run for the article, also one without, _nolabel).
r2_gene = abs(Gn.r2_adjusted); % |adjusted R2|, as submitted
cm = [0.6 0.6 0.6; TolCM(5,:)/255];   % q < 0.05 in [204 51 17], as the previous submission (user, 2026-11-19; the current ezPlot's getcm(2) is pink)
for showLabel = true
    fh = plt.fig([350,380]);
    scatter(sign(r).*r2_gene,-log10(pval),15,[0.6,0.6,0.6],"filled")
    hold on
    scatter(sign(r(h)).*r2_gene(h),-log10(pval(h)),15,cm(2,:),"filled")
    if showLabel
        text(sign(r(h)).*r2_gene(h),-log10(pval(h)),Gn.symbol(h),"FontSize",5)
        name = 'scfc_dist_vs_genes_volcano_r2_adjusted';
    else
        name = 'scfc_dist_vs_genes_volcano_r2_adjusted_nolabel';
    end
    xlim([-0.8,0.8])
    ylim([0,8])
    line([0,0],[0,8],'linestyle','--','color',[0.8 0.8 0.8])   % light grey, as the previous submission
    hold off
    plt.setAx(gca,axops)
    box on
    xticks(-0.8:0.4:0.8)
    yticks(0:2:8)   % ticks as submitted, set so the exported file keeps them (2026-11-24)
    xlabel('R^2'); ylabel('-log(p)')
    sfc.savepdf(name,fh,figDir)
end
