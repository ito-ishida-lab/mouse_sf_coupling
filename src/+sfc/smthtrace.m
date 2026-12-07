function y = smthtrace(x,win)
% smooths a trace by replacing the outliers with the median
if nargin == 2
    win = 10;
end

y = x(:);

YY = zeros(win, numel(y));

for k =-win/2:win/2
    if k<0
        YY(k+win/2+1, 1:end+k) = y(-k+1:end);
    else
        YY(k+win/2+1, k+1:end) = y(1:end-k);
    end
end

mYY = nanmedian(YY,1)';

ix = find(isnan(mYY) | isnan(y));
ix2 = find(~(isnan(mYY) | isnan(y)));
y(ix) = interp1(ix2, mYY(ix2), ix);
mYY(ix) = y(ix);

adiff = abs(y - mYY);
%[~, irr] = sort(adiff, 'descend');

TH = std(y(:))/3;

ireplace = adiff > TH;
y(ireplace) = mYY(ireplace);