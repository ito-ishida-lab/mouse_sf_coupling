function Cst = sc_communicability(SC, varargin)
% SC_BIPARTITE_COMMUNICABILITY_RECT  Communicability for rectangular SC via bipartite lift.
% A_bip = [0 W; W' 0], S = D^(-1/2) * A_bip * D^(-1/2),  C = expm(S).
% Returns only the source->target block Cst (Ns x Nt).
%
% Options:
%   'Scale'     : 'strength' (default) | 'spectral' | 'none'
%   'TopKEigs'  : [] (default = full expm; heavy) | k (low-rank approx)
%
% Low-rank trick (recommended): If S ≈ V*Λ*V', then
%   C ≈ V*exp(Λ)*V'  and  Cst = V_S * exp(Λ) * V_T'
% without forming the full Ntot x Ntot matrix.
%
% Ruix-ready (Aug 2025).

p = inputParser;
addParameter(p,'Scale','strength');
addParameter(p,'TopKEigs',[]);
parse(p,varargin{:});
scale = lower(p.Results.Scale);
k     = p.Results.TopKEigs;

W  = sparse(max(SC,0));    % Ns x Nt
Ns = size(W,1); Nt = size(W,2);
Ntot = Ns + Nt;

% Bipartite adjacency (symmetric)
A = [sparse(Ns,Ns), W; W.', sparse(Nt,Nt)];

% Scaling / normalization
switch scale
    case 'strength'
        d = full(sum(A,2)); d(d==0)=1;
        Dmh = spdiags(1./sqrt(d), 0, Ntot, Ntot);
        S = Dmh * A * Dmh;
    case 'spectral'
        rho = eigs(A,1,'la'); rho = max(abs(rho),1e-12);
        S = A / rho;
    case 'none'
        S = A;
    otherwise
        error('Unknown Scale: %s', scale);
end

if isempty(k)
    % Full expm (memory/time heavy for Ntot ~ 7000)
    E = expm(full(S));
    Cst = E(1:Ns, Ns+1:Ntot);
else
    % Low-rank symmetric eigen-decomposition
    [V, Lam] = eigs(S, k, 'la');            % Ntot x k
    Vs = V(1:Ns,:);                         % sources block
    Vt = V(Ns+1:end,:);                     % targets block
    eLam = exp(diag(Lam));                  % k x 1
    % Compute Vs * diag(eLam) * Vt' efficiently
    Cst = (Vs .* eLam.') * Vt.';            % Ns x Nt
    Cst = max(Cst, 0);                      % clip tiny negatives
end
end
