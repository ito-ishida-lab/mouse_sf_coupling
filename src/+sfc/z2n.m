function y = z2n(x)
% convert zeros to nan

y = x;
y(x == 0) = nan;
end