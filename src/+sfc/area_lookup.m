function out = area_lookup(sourceNames,sourceValues,targetNames,substitutions)
%AREA_LOOKUP Map named source values onto the Figure 4 target areas by name.
%   OUT = SFC.AREA_LOOKUP(SOURCENAMES,SOURCEVALUES,TARGETNAMES) resolves each
%   target acronym against the source acronyms and returns
%
%     out.value       numel(TARGETNAMES) x 1, NaN where nothing was found
%     out.status      per target: "matched", "missing_value", "absent" or
%                     "substituted"
%     out.source_row  row of SOURCENAMES that supplied each value, NaN if none
%     out.n           number of finite values
%
%   OUT = SFC.AREA_LOOKUP(...,SUBSTITUTIONS) then applies explicit
%   substitutions. SUBSTITUTIONS is a struct array with fields target and
%   source, both acronyms; each fills one target that is absent from the source
%   with the value of a named source row, and is recorded as "substituted".
%
%   Matching is case-insensitive and ignores surrounding whitespace, following
%   the strcmpi matching in the published figure script. Every panel of
%   Figure 4 goes through this one function, so the reconstruction resolves by
%   name in exactly one place rather than seven.
%
%   Errors rather than guesses when the input is ambiguous: duplicate source
%   acronyms, a substitution onto a target that already matched, or a
%   substitution from an acronym that is not present.
%
%   See also SFC.COUPLING_PHENOTYPE_INPUTS.
arguments
    sourceNames
    sourceValues (:,1) double
    targetNames
    substitutions struct = struct('target',{},'source',{})
end

source = normalize_names(sourceNames);
target = normalize_names(targetNames);
assert(numel(source) == numel(sourceValues), ...
    'area_lookup:sizeMismatch','%d source names but %d values', ...
    numel(source),numel(sourceValues));

repeated = unique(source(histcounts(categorical(source),categorical(unique(source))) > 1));
assert(isempty(repeated),'area_lookup:duplicateSource', ...
    'Duplicate source acronym: %s',strjoin(cellstr(repeated),', '));

nTarget = numel(target);
out.value = nan(nTarget,1);
out.status = repmat("absent",nTarget,1);
out.source_row = nan(nTarget,1);

for k = 1:nTarget
    hit = find(source == target(k));
    if isempty(hit), continue, end
    out.source_row(k) = hit;
    out.value(k) = sourceValues(hit);
    if isfinite(sourceValues(hit))
        out.status(k) = "matched";
    else
        out.status(k) = "missing_value";
    end
end

for k = 1:numel(substitutions)
    to = normalize_names({substitutions(k).target});
    from = normalize_names({substitutions(k).source});
    slot = find(target == to);
    assert(isscalar(slot),'area_lookup:unknownTarget', ...
        'Substitution target %s is not one of the target areas',to);
    assert(out.status(slot) == "absent",'area_lookup:substitutionConflict', ...
        'Substitution onto %s would overwrite a %s value',to,out.status(slot));
    hit = find(source == from);
    assert(isscalar(hit),'area_lookup:unknownSource', ...
        'Substitution source %s is not present in the source table',from);
    out.value(slot) = sourceValues(hit);
    out.source_row(slot) = hit;
    out.status(slot) = "substituted";
end

out.n = sum(isfinite(out.value));
end

function s = normalize_names(names)
s = strtrim(lower(string(names(:))));
end
