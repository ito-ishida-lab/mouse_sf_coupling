function scalebar(ops)
% plot scale bar on the current axis

defops.uX = 10; % 5 sec
defops.xUnit = 'sec';
defops.uY = 0.02; % 2% of the y axis
defops.yUnit = '% dF/F';
defops.fontSize = 14;
defops.lineWidth = 3;
defops.dU = 0.01; % relative to the x axis
defops.color = [0 0 0];

if nargin == 0
    ops = defops;
else
    ops = parseOps(ops,defops);
end

scaleT = ops.uX; % 5 sec
scaleA = ops.uY; % 2% of the y axis

hold on

% get axis limits
ax = gca;
xlim = get(ax,'xlim');
ylim = get(ax,'ylim');


%% plot time and amplitude scale bar length

dU = ops.dU*(xlim(2)-xlim(1));
dTextX = 3*ops.dU*(xlim(2)-xlim(1)); % X distance of the text from the vertical scale bar
dTextY = 8*ops.dU*(ylim(2)-ylim(1)); % Y distance of the text from the horizontal scale bar

% plot time scale bar
if ~isempty(scaleT)
    txtStr = sprintf('%.0f%s',scaleT,ops.xUnit);
    line([xlim(2)-scaleT xlim(2)]+dU,[ylim(1) ylim(1)],'color',ops.color,'linewidth',ops.lineWidth)
    text(xlim(2)-scaleT,ylim(1)-dTextY,txtStr,'horizontalalignment','left','fontsize',ops.fontSize)
end

% plot amplitude scale bar
if ~isempty(scaleA)
    txtStr = sprintf('%.2f%s',scaleA,ops.yUnit);
    line([xlim(2) xlim(2)]+dU,[ylim(1) ylim(1)+scaleA],'color',ops.color,'linewidth',ops.lineWidth)
    text(xlim(2)+dTextX,ylim(1),txtStr,'verticalalignment','middle','fontsize',ops.fontSize,'rotation',90)
    axis off
end

set(gca,'xlim',[xlim(1) xlim(2)+dU])
hold off
end
