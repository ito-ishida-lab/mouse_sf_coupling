function cmout = getcm(n)
% get a color combination which is color-blind friendly
% include the famous tol and okabeito color schemes
% Tol from https://cran.r-project.org/web/packages/khroma/vignettes/tol.html
% Okabe_Ito from https://jfly.uni-koeln.de/color/

if nargin == 0
    n = 1;
end


tol_bright = [
    68, 119, 170;    % blue    #4477AA
    238, 102, 119;   % red     #EE6677
    34, 136, 51;     % green   #228833
    204, 187, 68;    % yellow  #CCBB44
    102, 204, 238;   % cyan    #66CCEE
    170, 51, 119;    % magenta #AA3377
    187, 187, 187;   % grey    #BBBBBB
    ];

tol_vibrant = [
    238, 119, 51;    % orange  #EE7733
    0, 119, 187;     % blue    #0077BB
    51, 187, 238;    % cyan    #33BBEE
    238, 51, 119;    % magenta #EE3377
    204, 51, 17;     % red     #CC3311
    0, 153, 136;     % teal    #009988
    187, 187, 187;   % grey    #BBBBBB
    ];

tol_contrast = [
    221, 170, 0;     % yellow  #DDAA00
    187, 85, 102;    % red     #BB5566
    0, 68, 136;      % blue    #004488
    0, 0, 0;         % black   #000000
    ];

tol_light = [
    119, 170, 221;   % light_blue   #77AADD
    238, 136, 102;   % orange       #EE8866
    255, 238, 153;   % light_yellow #FFEE99
    255, 170, 187;   % pink         #FFAABB
    153, 221, 255;   % light_cyan   #99DDFF
    68, 187, 153;    % mint         #44BB99
    238, 238, 119;   % pear         #EEEE77
    170, 170, 0;     % olive        #AAAA00
    221, 221, 221;   % pale_grey    #DDDDDD
    ];


tol_muted = [
    204, 102, 119;   % rose      #CC6677
    51, 34, 136;     % indigo    #332288
    221, 204, 119;   % sand      #DDCC77
    17, 119, 51;     % green     #117733
    136, 204, 238;   % cyan      #88CCEE
    170, 68, 153;    % wine      #AA4499
    68, 170, 153;    % teal      #44AA99
    153, 153, 51;    % olive     #999933
    136, 34, 85;     % purple    #882255
    221, 221, 221;   % pale_grey #DDDDDD
    ];

okabeito = [
    0,   0,   0;     % black          #000000
    230, 159,   0;   % orange         #E69F00
    86, 180, 233;    % sky blue       #56B4E9
    0, 158, 115;     % bluish green   #009E73
    240, 228,  66;   % yellow         #F0E442
    0, 114, 178;     % blue           #0072B2
    213,  94,   0;   % vermillion     #D55E00
    204, 121, 167;   % reddish purple #CC79A7
    ];


pairs_a = [5,113,176;   202,  0, 32];
pairs_b = [123, 50,148;   0,136, 55];
pairs_c = [166, 97, 26;   1,133,113];

if isnumeric(n)
    
    if n == 1
        cm = [50,50,50]/255;
    elseif n > 1 && n <= 7
        cm = tol_bright(1:n,:)/255;
    elseif n == 8
        cm = okabeito/255;
    elseif n > 8 && n <= 10
        cm = tol_muted(1:n,:)/255;
    else
        % generate n distinct colors using HSV space
        hsvValues = linspace(0, 1, n + 1)';
        hsvValues(end) = []; % remove the last value to avoid duplication of the first color
        cm = hsv2rgb([hsvValues, ones(n, 1) * 0.7, ones(n, 1) * 0.9]);
    end
    
elseif ischar(n) || isstring(n)
    n = char(n);
    switch lower(n)
        case 'bright'
            cm = tol_bright/255;
        case 'vibrant'
            cm = tol_vibrant/255;
        case 'contrast'
            cm = tol_contrast/255;
        case 'light'
            cm = tol_light/255;
        case 'muted'
            cm = tol_muted/255;
        case 'okabeito'
            cm = okabeito/255;
        case 'tol'
            cm = tol_bright/255;
        case 'oka'
            cm = okabeito/255;
        case {'pa', 'p1'}
            cm = pairs_a/255;
        case {'pb', 'p2'}
            cm = pairs_b/255;
        case {'pc', 'p3'}
            cm = pairs_c/255;
        otherwise
            error('Unknown color scheme name.');
    end
end


% if no output argument, plot the colors as squares
if nargout == 0
    figure
    for i = 1:size(cm,1)
        subplot(1,size(cm,1),i)
        plot(0,0,'s','MarkerFaceColor',cm(i,:),'MarkerEdgeColor','none','MarkerSize',50)
        axis off
    end
else
    cmout = cm;
end

end