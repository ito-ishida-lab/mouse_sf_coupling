function flatmap = topview_project(data,pd,mode)
if ~exist('mode','var')
    mode = 'mean';
end
% project volume data to a topview flat map

if ~exist('pd','var') % load projection path
    try pd = load("topview_100.mat");
    catch
        error('cannot find path file')
    end
end

dsz = size(data);

if all(dsz == [132,80,114])
    data = permute(data,[3 2 1]);
end

dsz = size(data);

assert(all(dsz == pd.sizes),'wrong input data size')

surface = zeros(pd.n,1);

for i = 1:pd.n % for each point on the surface
    index = pd.paths(:,i)+1;
    index(index == 1) = [];
    switch mode
        case 'mean'
            surface(i) = mean(data(index));
        case 'max'
            surface(i) = max(data(index));
        case 'first'
            surface(i) = data(index(end));
        case 'sum'
            surface(i) = sum(data(index));
        case 'median'
            surface(i) = median(data(index));
    end
end

map = zeros(size(pd.lookupView));
map(pd.lookupIdx) = surface;
map = rot90(map,-1);
if nargout == 0
    plt.im(map)
else
    flatmap = map;
end
