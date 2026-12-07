function clim = getclim(data)
% GETCLIM returns the 1% and 99% percentiles for a given array

n = numel(data);

if n>1e7
    clim = [quantile(data(1:10000000),0.01),quantile(data(1:10000000),0.99)];
else
    clim = [quantile(data(:),0.01),quantile(data(:),0.99)];
end

if clim(2) < clim(1); t = clim(1); clim(1) = clim(2); clim(2) = t; end
if clim(2) == clim(1); clim(2) = clim(1) + .1; end

clim = double(clim);

end