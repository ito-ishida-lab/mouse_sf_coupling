function axops = axops_submitted(fontSize,lineWidth)
%AXOPS_SUBMITTED Axis options for plt.setAx in the style of the previous submission (260509).
%   AXOPS = SFC.AXOPS_SUBMITTED(FONTSIZE,LINEWIDTH) returns the current plt.setAx() defaults with
%   the panel's font size (pt) and axis line width (pt), ticks pointing in and MATLAB's default tick
%   length [0.01 0.025], as the 2025 ezPlot and the legacy scripts drew the submitted panels. The
%   current ezPlot default is 14 pt, 1 pt, ticks out, length 0.015 (2026-11-24:
%   font size, tick direction, tick labels and axis width as submitted). Each panel's
%   values are in tests/axis_style_reference.csv, with their source.
%
%   Default 15 pt and 1.5 pt: the 2025 plt.scatter.
arguments
    fontSize (1,1) double {mustBePositive} = 15
    lineWidth (1,1) double {mustBePositive} = 1.5
end
axops = plt.setAx();
axops.fontSize = fontSize;
axops.lineWidth = lineWidth;
axops.tickDir = 'in';
axops.tickLength = [0.01 0.025];
end
