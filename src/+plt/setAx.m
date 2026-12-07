function axops = setAx(axH, axOps)
% setAx - configure axis settings or return default settings
%
% --- Syntax ---
% axOps = plt.setAx()              % returns default settings struct
% plt.setAx(axH, axOps)            % applies settings to axes handle
%
% --- Inputs ---
% axH: axes handle (optional)
% axOps: struct containing axis settings (optional)
%
% --- Output ---
% axOps: struct with default axis settings (if no inputs provided)
%
% --- Supported Options (for publication-grade figures) ---
% Font properties:
%   fontSize: font size for ticks (default: 12)
%   fontName: font name (default: 'Arial')
%   fontWeight: 'normal' or 'bold' (default: 'normal')
%   labelFontSize: separate font size for labels (default: 13)
% Axis line properties:
%   lineWidth: line width for axis lines (default: 1.5)
%   tickDir: tick direction 'in', 'out', or 'both' (default: 'out')
%   tickLength: tick length [2D 3D] (default: [0.015 0.025])
%   box: 'on' or 'off' (default: 'on')
%   layer: 'bottom' or 'top' (default: 'bottom')
% Tick properties:
%   xTick, yTick: tick positions
%   xTickLabel, yTickLabel: tick labels
%   xTickLabelRotation, yTickLabelRotation: rotation angles
%   xMinorTick, yMinorTick: 'on' or 'off' (default: 'off')
% Label properties:
%   xLabel, yLabel: axis label strings
%   title: title string
% Grid properties:
%   xGrid, yGrid: 'on' or 'off' (default: 'off')
%   gridLineStyle: grid line style (default: ':')
%   gridAlpha: grid transparency (default: 0.15)
%   minorGridLineStyle, minorGridAlpha: minor grid properties
% Scale and limits:
%   xScale, yScale: 'linear' or 'log'
%   xLim, yLim: axis limits [min max]
% Appearance:
%   color: background color (default: 'none')
%   visible: 'on' or 'off'
%   axisMode: 'tight', 'equal', 'image', 'square', 'off', or 'normal'
%   clipping: 'on' or 'off' (default: 'on')
%
% --- Example ---
% % Get default settings
% axOps = plt.setAx();
%
% % Modify and apply settings
% axOps.fontSize = 12;
% axOps.box = 'off';
% plt.setAx(gca, axOps);
%
% % Or use directly
% plt.setAx(gca, struct('fontSize', 12, 'box', 'off', 'tickDir', 'out'));
%
% --- Revision History ---
% Feb, 2026, written by Copilot

% If no inputs, return default settings
if nargin == 0
    axops = getDefaultAxOps();
    return;
end

% If one input, assume it's axOps and apply to current axes
if nargin == 1
    if isstruct(axH)
        axOps = axH;
        axH = gca;
    else
        error('setAx: When called with one input, it must be a struct of axis options');
    end
end

% Apply settings using private applyAxSettings function
applyAxSettings(axH, axOps);

if nargout > 0; axops = axOps; end

end

function axOps = getDefaultAxOps()
% Return default axis options for publication-grade figures
axOps = struct();

% Font properties (publication-grade defaults)
axOps.fontName = 'Arial';
axOps.fontSize = 14;
axOps.labelFontSize = 16;
axOps.fontWeight = 'normal';

% Axis line properties
axOps.lineWidth = 1;
axOps.tickDir = 'out';
axOps.tickLength = [0.015 0.025];
axOps.box = 'off';
axOps.layer = 'bottom';

% Tick properties
axOps.xTickLabelRotation = 0;
axOps.yTickLabelRotation = 0;
axOps.xMinorTick = 'off';
axOps.yMinorTick = 'off';

% Grid properties
axOps.xGrid = 'off';
axOps.yGrid = 'off';
axOps.gridLineStyle = ':';
axOps.gridAlpha = 0.15;
axOps.minorGridLineStyle = ':';
axOps.minorGridAlpha = 0.1;

% Scale and appearance
axOps.xScale = 'linear';
axOps.yScale = 'linear';
axOps.color = 'none';
axOps.visible = 'on';
axOps.axisMode = 'normal';
axOps.clipping = 'on';

end
