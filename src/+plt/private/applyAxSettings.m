function applyAxSettings(axH, axOps)
% applyAxSettings - apply axis settings to an axes handle
%
% --- Syntax ---
% applyAxSettings(axH, axOps)
%
% --- Inputs ---
% axH: axes handle
% axOps: struct containing axis settings
%
% --- Supported Options ---
% Font properties:
%   fontSize: font size for axis labels and ticks (default: 12)
%   fontName: font name (default: 'Arial')
%   fontWeight: 'normal' or 'bold' (default: 'normal')
%   labelFontSize: separate font size for axis labels (default: same as fontSize)
% Axis line properties:
%   lineWidth: line width for axis lines (default: 1.5)
%   tickDir: tick direction 'in', 'out', or 'both' (default: 'out')
%   tickLength: tick length [2D 3D] (default: [0.015 0.025])
%   box: 'on' or 'off' (default: 'on')
%   layer: 'bottom' or 'top' (default: 'bottom')
% Tick properties:
%   xTick: x-axis tick positions
%   yTick: y-axis tick positions
%   xTickLabel: x-axis tick labels
%   yTickLabel: y-axis tick labels
%   xTickLabelRotation: rotation angle for x-tick labels (default: 0)
%   yTickLabelRotation: rotation angle for y-tick labels (default: 0)
%   xMinorTick: 'on' or 'off' (default: 'off')
%   yMinorTick: 'on' or 'off' (default: 'off')
% Label properties:
%   xLabel: x-axis label string
%   yLabel: y-axis label string
%   title: title string
% Grid properties:
%   xGrid: 'on' or 'off' (default: 'off')
%   yGrid: 'on' or 'off' (default: 'off')
%   gridLineStyle: '-', '--', ':', or '-.' (default: ':')
%   gridAlpha: grid transparency (default: 0.15)
%   minorGridLineStyle: style for minor grid (default: ':')
%   minorGridAlpha: minor grid transparency (default: 0.1)
% Scale and limits:
%   xScale: 'linear' or 'log' (default: 'linear')
%   yScale: 'linear' or 'log' (default: 'linear')
%   xLim: x-axis limits [min max]
%   yLim: y-axis limits [min max]
% Appearance:
%   color: background color (default: 'none')
%   visible: 'on' or 'off' (default: 'on')
%   axisMode: 'tight', 'equal', 'image', 'square', 'off', or 'normal'
%   clipping: 'on' or 'off' (default: 'on')
%
% --- Revision History ---
% Feb, 2026, written by Copilot

% Apply each setting if present in axOps

% Font properties
if isfield(axOps, 'fontName')
    set(axH, 'FontName', axOps.fontName);
end

if isfield(axOps, 'fontSize')
    set(axH, 'FontSize', axOps.fontSize);
end

if isfield(axOps, 'fontWeight')
    set(axH, 'FontWeight', axOps.fontWeight);
end

% Axis line properties
if isfield(axOps, 'lineWidth')
    set(axH, 'LineWidth', axOps.lineWidth);
end

if isfield(axOps, 'tickDir')
    set(axH, 'TickDir', axOps.tickDir);
end

if isfield(axOps, 'tickLength')
    set(axH, 'TickLength', axOps.tickLength);
end

if isfield(axOps, 'box')
    if strcmpi(axOps.box, 'on')
        box(axH, 'on');
    else
        box(axH, 'off');
    end
end

if isfield(axOps, 'layer')
    set(axH, 'Layer', axOps.layer);
end

% Tick properties
if isfield(axOps, 'xTick')
    set(axH, 'XTick', axOps.xTick);
end

if isfield(axOps, 'yTick')
    set(axH, 'YTick', axOps.yTick);
end

if isfield(axOps, 'xTickLabel')
    set(axH, 'XTickLabel', axOps.xTickLabel);
end

if isfield(axOps, 'yTickLabel')
    set(axH, 'YTickLabel', axOps.yTickLabel);
end

if isfield(axOps, 'xTickLabelRotation')
    set(axH, 'XTickLabelRotation', axOps.xTickLabelRotation);
end

if isfield(axOps, 'yTickLabelRotation')
    set(axH, 'YTickLabelRotation', axOps.yTickLabelRotation);
end

if isfield(axOps, 'xMinorTick')
    set(axH, 'XMinorTick', axOps.xMinorTick);
end

if isfield(axOps, 'yMinorTick')
    set(axH, 'YMinorTick', axOps.yMinorTick);
end

% Label properties
if isfield(axOps, 'xLabel')
    labelFS = get(axH, 'FontSize');
    if isfield(axOps, 'labelFontSize')
        labelFS = axOps.labelFontSize;
    end
    xlabel(axH, axOps.xLabel, 'FontSize', labelFS, 'FontWeight', get(axH, 'FontWeight'));
end

if isfield(axOps, 'yLabel')
    labelFS = get(axH, 'FontSize');
    if isfield(axOps, 'labelFontSize')
        labelFS = axOps.labelFontSize;
    end
    ylabel(axH, axOps.yLabel, 'FontSize', labelFS, 'FontWeight', get(axH, 'FontWeight'));
end

if isfield(axOps, 'title')
    labelFS = get(axH, 'FontSize');
    if isfield(axOps, 'labelFontSize')
        labelFS = axOps.labelFontSize;
    end
    title(axH, axOps.title, 'FontSize', labelFS, 'FontWeight', get(axH, 'FontWeight'));
end

% Grid properties
if isfield(axOps, 'xGrid')
    set(axH, 'XGrid', axOps.xGrid);
end

if isfield(axOps, 'yGrid')
    set(axH, 'YGrid', axOps.yGrid);
end

if isfield(axOps, 'gridLineStyle')
    set(axH, 'GridLineStyle', axOps.gridLineStyle);
end

if isfield(axOps, 'gridAlpha')
    set(axH, 'GridAlpha', axOps.gridAlpha);
end

if isfield(axOps, 'minorGridLineStyle')
    set(axH, 'MinorGridLineStyle', axOps.minorGridLineStyle);
end

if isfield(axOps, 'minorGridAlpha')
    set(axH, 'MinorGridAlpha', axOps.minorGridAlpha);
end

% Scale and limits
if isfield(axOps, 'xScale')
    set(axH, 'XScale', axOps.xScale);
end

if isfield(axOps, 'yScale')
    set(axH, 'YScale', axOps.yScale);
end

if isfield(axOps, 'xLim')
    set(axH, 'XLim', axOps.xLim);
end

if isfield(axOps, 'yLim')
    set(axH, 'YLim', axOps.yLim);
end

% Appearance
if isfield(axOps, 'color')
    set(axH, 'Color', axOps.color);
end

if isfield(axOps, 'visible')
    set(axH, 'Visible', axOps.visible);
end

if isfield(axOps, 'clipping')
    set(axH, 'Clipping', axOps.clipping);
end

if isfield(axOps, 'axisMode')
    switch lower(axOps.axisMode)
        case 'tight'
            axis(axH, 'tight');
        case 'equal'
            axis(axH, 'equal');
        case 'image'
            axis(axH, 'image');
        case 'square'
            axis(axH, 'square');
        case 'off'
            axis(axH, 'off');
        case 'normal'
            axis(axH, 'normal');
    end
end

end
