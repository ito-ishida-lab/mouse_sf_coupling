function savepng(fname,h,folder)
% save a figure as PNG to folder, default workpath.figfld (no .fig in this repository)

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
