function labels = module_labels(module,areaNames)
%MODULE_LABELS Harris 2019 module label for each cortical area.
%   LABELS = SFC.MODULE_LABELS(MODULE,AREANAMES) returns a
%   numel(AREANAMES) x 1 string of module names, in the order of AREANAMES.
%   MODULE is the struct added to cortex_index.mat, one field per module
%   holding that module's acronyms.
%
%   Errors if any area carries no label or more than one. An unlabelled area
%   would drop out of the module control without saying so, and a doubly
%   labelled one would make the control's groups depend on field order.
%
%   Matching is case-insensitive and ignores surrounding whitespace, as in
%   SFC.AREA_LOOKUP.
%
%   See also SFC.AREA_LOOKUP, SFC.COUPLING_PHENOTYPE_INPUTS.
arguments
    module (1,1) struct
    areaNames
end
area = strtrim(lower(string(areaNames(:))));
labels = strings(numel(area),1);
names = string(fieldnames(module));

for k = 1:numel(names)
    members = strtrim(lower(string(module.(names(k))(:))));
    hit = ismember(area,members);
    clash = hit & labels ~= "";
    assert(~any(clash),'module_labels:duplicate', ...
        'Area %s appears in more than one module',strjoin(area(clash),', '));
    labels(hit) = names(k);
end

gap = labels == "";
assert(~any(gap),'module_labels:unlabelled', ...
    'Area %s carries no module label',strjoin(area(gap),', '));
end
