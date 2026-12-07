function xr = imRot(x,k)
% imrot rotate a image or entire XYT array counterclockwise by k x 90 degree
% INPUT
% x[XY or XYT], input data
% k[int], number of 90 degree rotate (optional, default is 1)

% OUTPUT
% xr[XY], data after rotation

% written by RuiX.Li in Apr, 2021

if nargin == 1; k = 1; end

if ismatrix(x)
    xr = rot90(x,k);
else
    xr = zeros(size(x));
    for i = 1:size(x,3)
        xr(:,:,i) = rot90(x(:,:,i),k);
    end
    
end
