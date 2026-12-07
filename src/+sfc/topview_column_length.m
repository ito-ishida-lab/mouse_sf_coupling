function L = topview_column_length(tpd)
%TOPVIEW_COLUMN_LENGTH Voxels along each top-view projection path, as a flat map.
%   L = SFC.TOPVIEW_COLUMN_LENGTH(TPD) returns, for every flat-map pixel, the
%   number of volume voxels that TOPVIEW_PROJECT combines into it (TPD from
%   topview_100.mat), laid out exactly as TOPVIEW_PROJECT lays out its output.
%   A 'sum' projection divided by L is the 'mean' projection. Pixels outside the
%   projection are 0.
%
%   See also TOPVIEW_PROJECT.
n = zeros(tpd.n,1);
for i = 1:tpd.n
    n(i) = nnz(tpd.paths(:,i));      % zeros pad the paths (index 0 is dropped)
end
L = zeros(size(tpd.lookupView));
L(tpd.lookupIdx) = n;
L = rot90(L,-1);
end
