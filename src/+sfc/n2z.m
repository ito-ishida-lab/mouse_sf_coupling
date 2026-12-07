function y = n2z(x)
% replace nan to zero in x

y = x;
y(isnan(y)) = 0;
y(isinf(y)) = 0;
end