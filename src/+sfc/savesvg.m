function savesvg(fname,h,folder)
% save a figure as PNG to folder, default workpath.figfld (as run for the article it also
% wrote an SVG and a .fig; this repository redraws the published PNGs only)

if nargin < 2 || isempty(h)
    h = gcf;
end
sfc.get_paths;
if nargin < 3
    folder = workpath.figfld;
end
fname = char(sfc.filepart(fname,"n"));
plt.save(h,[fname '.png'],'dpi',600,'formatName',true,'savePath',folder)
end
