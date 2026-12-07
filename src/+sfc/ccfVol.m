function imH = ccfVol(VOL,mask,cmap)
% plot 3D volume data of brain aligned to CCF space
% keyboard shortcut:
% h: home view
% l: left view
% r: right view
% f: front view
% t: top view
% c: change background color

% reorder the VOL as dv-ml-ap
[~,porder] = sort(size(VOL));
VOL = permute(VOL,porder);
VOL = rescale(VOL,0,255);

if exist('mask','var') && ~isempty(mask)
    mask = permute(mask,porder);
    brain_volume = bwmorph3(bwmorph3(mask>0,'majority'),'majority');
    VOL(brain_volume) = VOL(brain_volume) + 1;
end

VOL = flip(VOL,1);
h = volshow(VOL);
[dv,ml,ap] = size(VOL,[1,2,3]);

% set apperance
viewer = h.Parent;
viewer.BackgroundGradient = "off";
viewer.BackgroundColor = [1,1,1];
viewer.OrientationAxes = "off";
viewer.Lighting = "off";
h.Alphamap = linspace(0,1,256);
%h.RenderingStyle = "MaximumIntensityProjection";
%alphad = ones(size(VOL));
%alphad(VOL==0)=0;
%h.AlphaData = alphad;

% set to home position view
% X = ml, Y = dv, Z = ap
viewer.CameraTarget = [ml/2,dv/2,ap/2];
viewer.CameraUpVector = [0,1,0];
viewer.CameraPosition = [-1.5*ml,3*dv,-ap];
viewer.CameraZoom = 1.3;

colorFlg = 1;

figH = viewer.Parent;

set(figH,'KeyPressFcn',@setViews);

if nargin < 3
    h.Colormap = plasma(256);
else
    h.Colormap = cmap;
end

    function setViews(h,keydata)
        
        switch keydata.Key
            
            case 'h' % home view
                viewer.CameraTarget = [ml/2,dv/2,ap/2];
                viewer.CameraUpVector = [0,1,0];
                viewer.CameraPosition = [-1.5*ml,3*dv,-ap];
                viewer.CameraZoom = 1.3;
            case 'l' % left side view
                viewer.CameraTarget = [ml/2,dv/2,ap/2];
                viewer.CameraUpVector = [0,1,0];
                viewer.CameraPosition = [-1.5*ml,dv/2,ap/2];
                viewer.CameraZoom = 1.3;
            case 'r' % right side view
                viewer.CameraTarget = [ml/2,dv/2,ap/2];
                viewer.CameraUpVector = [0,1,0];
                viewer.CameraPosition = [1.5*ml,dv/2,ap/2];
                viewer.CameraZoom = 1.3;
            case 'f' % front view
                viewer.CameraTarget = [ml/2,dv/2,ap/2];
                viewer.CameraUpVector = [0,1,0];
                viewer.CameraPosition = [ml/2,dv/2,-ap/2];
                viewer.CameraZoom = 1.3;
            case 't' % top view
                viewer.CameraTarget = [ml/2,dv/2,ap/2];
                viewer.CameraUpVector = [0,0,-1];
                viewer.CameraPosition = [ml/2,3*dv,ap/2];
                viewer.CameraZoom = 1.3;
            case 'c' % switch background color
                colorFlg = 1 - colorFlg;

        end
        
        if colorFlg
            viewer.BackgroundColor = [1,1,1];
        else
            viewer.BackgroundColor = [0.0,0.0,0.0];
        end
        
    end

if nargout > 0; imH = figH; end

end