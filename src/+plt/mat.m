function fH = mat(M,ops,args)
% plot matrix or heatmap with row/column labels
%
% --- Syntax ---
% fH = plt.mat(M,*ops,*args)
% M, a numeric matrix or 3D stack of matrices to plot
% ops, a struct with specific options (optional)
% args, name-value paired arguments (optional)
%
% mask:
% 'none', no masking (default)
% 'diag', mask diagonal elements
% 'upper', mask upper triangle
% 'lower', mask lower triangle
%
% --- Example ---
% M = randn(10,10);
% plt.mat(M,'labelR',cellstr(num2str((1:10)')),'labelC',cellstr(num2str((1:10)')),'showcb',true);
%
% % Stack of matrices
% M3D = randn(5,5,3);
% plt.mat(M3D,'pos',[1,3]);
%
% --- Revision History ---
% Nov, 2020, written by R.Li
% Jun, 2022, updated by R.Li
% Jun, 2023, updated by R.Li
% Dec, 2025, updated by R.Li
arguments
    M
    ops struct = struct()
    args.clim double = [min(M(:)), max(M(:))]
    args.cm double = parula(256)
    args.showcb logical = false; % whether to show color bar
    args.layout double = []
    args.rowLabel cell = {}
    args.colLabel cell = {}
    args.title cell = {}
    args.showValues logical = false % to be implemented
    args.ticks {mustBeMember(args.ticks, {'on', 'off'})} = 'on';
    args.textSize double = 12
    args.axisEqual logical = true;
    args.mask {mustBeMember(args.mask, {'none', 'diag', 'upper', 'lower'})} = 'none'
    args.maskVal double = NaN
    args.fig = []; % pass a figure handle to plot
    args.tag = 'mat';
end

ops = applyOps(ops,args);

M = double(M);

if ~isempty(ops.rowLabel)
    if length(ops.rowLabel) ~= size(M,1)
        warning('unmatched rowLabel with data row number')
    end
end

if ~isempty(ops.colLabel)
    if length(ops.colLabel) ~= size(M,2)
        warning('unmatched colLabel number with data column')
    end
end

if ismatrix(M)
    if isempty(ops.fig)
        h = fig([400,300]);
        h.Name = ops.tag;
        h.Tag = ops.tag;
    else
        h = figure(ops.fig);
        h.NumberTitle = 'off';
        h.Name = ops.tag;
        h.Tag = ops.tag;
    end

    [d1,d2] = size(M);

    switch ops.mask
        case 'diag'
            M(1:min(d1,d2)+1:end) = ops.maskVal;
        case 'upper'
            M(triu(true(size(M)),1)) = ops.maskVal;
        case 'lower'
            M(tril(true(size(M)),-1)) = ops.maskVal;
    end

    h = imagesc(M,ops.clim);
    
    if ops.axisEqual
        axis equal;
    end
    axis tight;

    colormap(ops.cm)
    h.AlphaData = ~isnan(h.CData); % set NaN color to gray
    ax = gca;
    set(ax, 'box', 'off', 'color', 'none');

    if strcmp(ops.ticks,'off')
        ax.XTick = [];
        ax.YTick = [];
    else
        ax.XTick = 1:d2;
        ax.YTick = 1:d1;
        ax.XTickLabel = [];
        ax.YTickLabel = [];
        ax.TickDir = 'out';
        ax.TickLength = [0.02, 0.02];

        if ~isempty(ops.rowLabel)
            ax.YTickLabel = ops.rowLabel;
            ax.FontSize = ops.textSize;
            ax.FontWeight = 'Normal';
        end

        if ~isempty(ops.colLabel)
            ax.XTickLabel = ops.colLabel;
            ax.FontSize = ops.textSize;
            ax.FontWeight = 'Normal';
        end
    end


    if ~isempty(ops.title) && ~isempty(ops.title{1})
        title(ops.title{1},'FontSize',ops.textSize,'FontWeight','normal')
    end

    if ops.showcb
        cb = colorbar;
        cb.FontWeight = 'Normal';
        cb.FontSize = ops.textSize;
    end

    % Display values in cells if requested
    if ops.showValues
        hold on;
        for i = 1:d1
            for j = 1:d2
                if ~isnan(M(i,j))
                    % Get the color for this value
                    textColor = getTextColor(M(i,j), ops.clim, ops.cm);
                    % Display the value
                    text(j, i, sprintf('%.2f', M(i,j)), ...
                        'HorizontalAlignment', 'center', ...
                        'VerticalAlignment', 'middle', ...
                        'Color', textColor, ...
                        'FontSize', ops.textSize * 0.8);
                end
            end
        end
        hold off;
    end

else
    [d1,d2,N] = size(M);

    layout = ops.layout;

    if isempty(layout) || layout(1)*layout(2) < N
        if N <= 3
            layout = [1,N];
        else
            numcol = ceil(sqrt(N));
            numrow = ceil(N/numcol);
            layout = [numrow,numcol];
        end
    end

    imHight = min(800,layout(1)*300);
    imWidth = min(800,layout(2)*320);

    if isempty(ops.fig)
        h = fig([imWidth,imHight]);
        h.Name = ops.tag;
        h.Tag = ops.tag;
    else
        h = figure(ops.fig);
        h.NumberTitle = 'off';
        h.Name = ops.tag;
        h.Tag = ops.tag;
    end

    for np = 1:N
        subax(np) = subplot(layout(1),layout(2),np);

        switch ops.mask
            case 'diag'
                M(1:min(d1,d2)+1:end,np) = ops.maskVal;
            case 'upper'
                M(triu(true(size(M(:,:,np))),1),np) = ops.maskVal;
            case 'lower'
                M(tril(true(size(M(:,:,np))),-1),np) = ops.maskVal;
        end

        h = imagesc(M(:,:,np),ops.clim);
        axis equal; axis tight;
        set(gca, 'box', 'off', 'color', 'none');
        colormap(ops.cm)
        h.AlphaData = ~isnan(h.CData); % set NaN color to gray

        ax = gca;
        ax.XTick = 1:d2;
        ax.YTick = 1:d1;
        ax.TickDir = 'out';

        if ~isempty(ops.rowLabel) && np == 1
            ax.YTickLabel = ops.rowLabel;
            ax.FontSize = ops.textSize;
            ax.FontWeight = 'Normal';
            ax.TickLength = [0.02, 0.02];
        else
            ax.YTickLabel = [];
            ax.TickLength = [0, 0];
        end

        if ~isempty(ops.colLabel) && np == 1
            ax.XTickLabel = ops.colLabel;
            ax.FontSize = ops.textSize;
            ax.FontWeight = 'Normal';
            ax.TickLength = [0.02, 0.02];
        else
            ax.XTickLabel = [];
            ax.TickLength = [0, 0];
        end

        if ~isempty(ops.title) && length(ops.title) >= np && ~isempty(ops.title{np})
            title(ops.title{np},'FontSize',ops.textSize,'FontWeight','normal')
        end

        % Display values in cells if requested
        if ops.showValues
            hold on;
            for i = 1:d1
                for j = 1:d2
                    if ~isnan(M(i,j,np))
                        % Get the color for this value
                        textColor = getTextColor(M(i,j,np), ops.clim, ops.cm);
                        % Display the value
                        text(j, i, sprintf('%.2f', M(i,j,np)), ...
                            'HorizontalAlignment', 'center', ...
                            'VerticalAlignment', 'middle', ...
                            'Color', textColor, ...
                            'FontSize', ops.textSize * 0.8);
                    end
                end
            end
            hold off;
        end
    end

    if ops.showcb
        figure(h)
        cb = colorbar;
        cb.FontWeight = 'Normal';
        cb.FontSize = ops.textSize;
    end

end

if nargout > 0; fH = h; end

end

function textColor = getTextColor(value, clim, cm)
% Determine text color (black or white) based on background color brightness
% to ensure visibility

% Normalize value to [0, 1] range based on color limits
normalizedValue = (value - clim(1)) / (clim(2) - clim(1));
normalizedValue = max(0, min(1, normalizedValue)); % Clamp to [0, 1]

% Get color from colormap
cmapIndex = round(normalizedValue * (size(cm, 1) - 1)) + 1;
cmapIndex = max(1, min(size(cm, 1), cmapIndex));
bgColor = cm(cmapIndex, :);

% Calculate relative luminance using ITU-R BT.709 coefficients
luminance = 0.2126 * bgColor(1) + 0.7152 * bgColor(2) + 0.0722 * bgColor(3);

% Use white text for dark backgrounds, black text for light backgrounds
if luminance < 0.5
    textColor = [1, 1, 1]; % White
else
    textColor = [0, 0, 0]; % Black
end
end