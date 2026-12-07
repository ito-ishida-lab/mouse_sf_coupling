function EUD = get_euclidean_distance(source_indx, target_index, imSize)
    source_indx  = source_indx(:);
    target_index = target_index(:);
    [sr, sc] = ind2sub(imSize, source_indx);
    [tr, tc] = ind2sub(imSize, target_index);
    Xd = bsxfun(@minus, sc, tc.');
    Yd = bsxfun(@minus, sr, tr.');
    EUD = hypot(Xd, Yd);
end
