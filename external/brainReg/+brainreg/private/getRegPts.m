function regPtsXY = getRegPts(FOVin, ccf)
% select 5 CCF Map registration points on data FOV

% the reference points of allen CCF map are at:
% left[1], right[2], and center[3] base of OBs
% posterior end of RS[4] and the bregma[5]

[d1,d2,~] = size(FOVin);

if d1 ~= d2; warning('FOV better be square'); end

ccfname = 'allenCCFMap.mat';

if ~exist('ccf','var') || isempty(ccf)
    try
        % load allenCCFMap at the same file path as this function
        ccf = load(fullfile(fileparts(mfilename('fullpath')),ccfname));
    catch
        warning('no defined CCF, select one')
    [file_name, pathname] = uigetfile('*.mat', 'select ccf data');
    ccfDir = fullfile(pathname, file_name);
    ccf = load(ccfDir);
    end
end

edgeMap = ccf.edgeMapSP;
% edgeMap = ccf.edgeMap;
refPts = ccf.refPtsXY_SP;
% refPts = ccf.refPtsXY;
bregma = ccf.bregmaXY_SP;
% bregma = ccf.bregmaXY;

cm = jet(5);
h = figure('Position',[100 250 1200 500]);
subplot(1,2,1)
imagesc(edgeMap);
colormap(gray(32));
title('ccf edgeMapSP')
axis equal off;
hold on;

for i = 1:4
    plot(refPts(i, 1), refPts(i, 2), '+', 'lineStyle', 'none', 'MarkerSize', 20, 'LineWidth', 2,'color', cm(i,:));
    text(refPts(i, 1)+(d1/20),refPts(i, 2)+(d1/20),num2str(i),'color',cm(i,:),'FontSize',14,'FontWeight','bold');
end

plot(bregma(1), bregma(2), '*',  'lineStyle','none', 'MarkerSize', 20, 'LineWidth', 2,'color', cm(5,:));
text(bregma(1)+(d1/20),bregma(2)+(d1/20),'5','color',cm(5,:),'FontSize',14,'FontWeight','bold');

subplot(1,2,2)
imagesc(rescale(FOVin(:,:,1)));
colormap(gray(32));
title('select points on FOV')
axis equal off;

%[regpointsX,regpointsY,~] = impixel;
[regpointsX,regpointsY] = ginputc(5,'Color','r','LineWidth',2,'ShowPoints',true,'ConnectPoints',false);

if size(regpointsX,1) ~= 5
    error('wrong reference point selected')
end


regPtsXY = [regpointsX, regpointsY];
close(h)

end