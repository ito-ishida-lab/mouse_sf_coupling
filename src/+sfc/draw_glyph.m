function draw_glyph(ax,y,theta,se,lo,hi,colour,boxHeight)
% Whisker with caps from LO to HI, an optional box at +/- SE, and a marker at
% THETA, as in make_omission_figure.m. Pass SE empty to draw no box.
plot(ax,[lo hi],[y y],'-','Color',colour,'LineWidth',0.9)
for v = [lo hi]
    plot(ax,[v v],y + boxHeight*[-0.9 0.9],'-','Color',colour,'LineWidth',1.2)
end
if ~isempty(se)
    patch(ax,theta + se*[-1 1 1 -1],y + boxHeight*[-1 -1 1 1], ...
        colour,'FaceAlpha',0.30,'EdgeColor',colour,'LineWidth',0.9)
end
plot(ax,theta,y,'o','MarkerSize',4.5,'MarkerFaceColor',colour, ...
    'MarkerEdgeColor','w','LineWidth',0.8)
end