function R = run_rect_sfc_cv(SC, EUD, PL, Cst, FC, opts)
% RUN_RECT_SFC_CV  Predict rectangular FC (Ns x Nt) from SC/EUD/PL/Cst with nested-CV ridge.
% Models per seed (row): SC-only, EUD-only, PLinv (=1./PL), Cst, and COMBINED
% [SC, EUD, PLinv, Cst]. COMBINED includes EUD since 2026-11-18 (user: the
% SC-augmented model includes distance everywhere, as the global model of Fig.
% S7d); it was [SC, PLinv, Cst] before. The folds and the other models do not
% depend on COMBINED's columns, so they are unchanged.
%
% Inputs:
%   SC  : Ns x Nt (projection density; nonnegative)
%   EUD : Ns x Nt (Euclidean distance)
%   PL  : Ns x Nt (shortest-path lengths; Inf if unreachable)
%   Cst : Ns x Nt (communicability S->T block)
%   FC  : Ns x Nt (functional connectivity; ideally Fisher-z)
%   opts: (optional) struct fields:
%         K_outer=5, K_inner=3, ridge_grid=logspace(-4,4,17), standardizeX=true
%
% Output:
%   R.model_names = {'SC','EUD','PLinv','Cst','COMBINED'}
%   R.seed_R2.(name)   : Ns x 1 held-out R^2 per seed
%   R.seed_R.(name)    : Ns x 1 held-out corr(y, yhat) per seed
%   R.delta_R2         : table with ΔR^2 vs SC-only
%   R.options          : opts used
%
% Ruix-ready (Aug 2025).

if nargin < 6, opts = struct; end
opts = set_default(opts,'K_outer',5);
opts = set_default(opts,'K_inner',3);
opts = set_default(opts,'ridge_grid',logspace(-4,4,17));
opts = set_default(opts,'standardizeX',true);

[Ns, Nt] = size(SC);
assert(isequal(size(EUD), [Ns Nt]) && isequal(size(PL), [Ns Nt]) && isequal(size(Cst), [Ns Nt]) && isequal(size(FC), [Ns Nt]), ...
    'SC, EUD, PL, Cst, FC must all be Ns x Nt');

% ---------- Features ----------
SCf   = double(max(SC,0));
PLinv = 1./double(PL);          % efficiency
PLinv(~isfinite(PLinv)) = 0;    % Inf/NaN -> 0
Csf   = double(max(Cst,0));

model_names = {'SC','EUD','PLinv','Cst','COMBINED'};
for m = 1:numel(model_names)
    seed_R2.(model_names{m}) = nan(Ns,1); %#ok<AGROW>
    seed_R.(model_names{m})  = nan(Ns,1); %#ok<AGROW>
end

% ---------- Seed loop ----------
for s = 1:Ns
    y = FC(s,:).'; y(~isfinite(y)) = 0;

    X_SC   = { SCf(s,:).' };
    X_EUD   = { EUD(s,:).' };
    X_PL   = { PLinv(s,:).' };
    X_CST  = { Csf(s,:).' };
    X_COMB = { [SCf(s,:).', EUD(s,:).', PLinv(s,:).', Csf(s,:).'] };   % EUD since 2026-11-18

    [R2_sc,  r_sc ] = nested_cv_ridge_targets(y, X_SC,   opts);
    [R2_eud,  r_eud ] = nested_cv_ridge_targets(y, X_EUD,   opts);
    [R2_pl,  r_pl ] = nested_cv_ridge_targets(y, X_PL,   opts);
    [R2_cst, r_cst] = nested_cv_ridge_targets(y, X_CST,  opts);
    [R2_cmb, r_cmb] = nested_cv_ridge_targets(y, X_COMB, opts);

    seed_R2.SC(s)      = R2_sc;   seed_R.SC(s)      = r_sc;
    seed_R2.EUD(s)     = R2_eud;  seed_R.EUD(s)     = r_eud;
    seed_R2.PLinv(s)   = R2_pl;   seed_R.PLinv(s)   = r_pl;
    seed_R2.Cst(s)     = R2_cst;  seed_R.Cst(s)     = r_cst;
    seed_R2.COMBINED(s)= R2_cmb;  seed_R.COMBINED(s)= r_cmb;
end

% ---------- ΔR² vs SC-only ----------
delta = table();
delta.EUD      = seed_R2.EUD      - seed_R2.SC;
delta.PLinv    = seed_R2.PLinv    - seed_R2.SC;
delta.Cst      = seed_R2.Cst      - seed_R2.SC;
delta.COMBINED = seed_R2.COMBINED - seed_R2.SC;

% ---------- Pack ----------
R.model_names = model_names;
R.seed_R2     = seed_R2;
R.seed_R      = seed_R;
R.delta_R2    = delta;
R.options     = opts;
end

% ===================== Local helpers =====================

function [R2, R] = nested_cv_ridge_targets(y, Xcands, opts)
Kout = opts.K_outer; Kin = opts.K_inner; lamgrid = opts.ridge_grid;
Nt = numel(y);
folds = kfold_indices(Nt, Kout);
yhat = nan(Nt,1);

for k = 1:Kout
    te = (folds==k); tr = ~te;
    ytr = y(tr); yte = y(te); %#ok<NASGU>

    best_R2 = -inf; best_c = 1; best_lam = lamgrid(1);

    % ----- inner CV -----
    for c = 1:numel(Xcands)
        X = Xcands{c};
        Xin = X(tr,:);
        folds_in = kfold_indices(sum(tr), Kin);
        cvR2 = nan(Kin, numel(lamgrid));
        for kk = 1:Kin
            va = (folds_in==kk); tr2 = ~va;
            Xtr = Xin(tr2,:); ytr2 = ytr(tr2);
            Xva = Xin(va,:);  yva  = ytr(va);

            [Xtr, mu, sig] = standardize_cols(Xtr, opts.standardizeX);
            Xva = apply_standardize(Xva, mu, sig);
            ytr2 = ytr2 - mean(ytr2);
            yva  = yva  - mean(yva);

            XtX = Xtr.'*Xtr; Xty = Xtr.'*ytr2;
            for li = 1:numel(lamgrid)
                lam = lamgrid(li);
                beta = (XtX + lam*eye(size(XtX))) \ Xty;
                ypred = Xva*beta;
                cvR2(kk,li) = rsq(yva, ypred);
            end
        end
        [mR2, li_star] = max(mean(cvR2,1,'omitnan'));
        if mR2 > best_R2
            best_R2 = mR2; best_c = c; best_lam = lamgrid(li_star);
        end
    end

    % ----- refit on full training with chosen hyper-params -----
    Xfull = Xcands{best_c};
    Xtr = Xfull(tr,:); Xte = Xfull(te,:);
    ytr = y(tr);

    [Xtr, mu, sig] = standardize_cols(Xtr, opts.standardizeX);
    Xte = apply_standardize(Xte, mu, sig);
    ytr = ytr - mean(ytr);

    XtX = Xtr.'*Xtr; Xty = Xtr.'*ytr;
    beta = (XtX + best_lam*eye(size(XtX))) \ Xty;
    yhat(te) = Xte * beta;
end

% Metrics
y0  = y - mean(y);
yh0 = yhat - mean(yhat,'omitnan');
R2 = rsq(y0, yh0);
R  = corr(y, yhat, 'rows','complete'); if ~isfinite(R), R=0; end
end

function [X, mu, sig] = standardize_cols(X, doStd)
if doStd
    mu = mean(X,1,'omitnan');
    sig = std(X,0,1,'omitnan'); sig(sig==0)=1;
    X = (X - mu) ./ sig;
else
    mu = zeros(1,size(X,2)); sig = ones(1,size(X,2));
end
X(~isfinite(X)) = 0;
end

function X = apply_standardize(X, mu, sig)
X = (X - mu) ./ sig;
X(~isfinite(X)) = 0;
end

function f = rsq(y, yhat)
num = sum((y - yhat).^2, 'omitnan');
den = sum((y - mean(y,'omitnan')).^2, 'omitnan');
if den<=0, f = 0; else, f = 1 - num/den; end
end

function folds = kfold_indices(T, K)
idx = randperm(T);
folds = zeros(T,1);
edges = round(linspace(0,T,K+1));
for k=1:K
    folds(idx(edges(k)+1:edges(k+1))) = k;
end
end

function f = set_default(f, name, val)
if ~isfield(f,name) || isempty(f.(name)), f.(name) = val; end
end
