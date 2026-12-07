function [PL,hops] = sc_shortest_paths(SC,varargin)
%SC_SHORTEST_PATHS Shortest path lengths on the directed SC graph, indirect paths included.
%   [PL,hops] = sfc.sc_shortest_paths(SC) returns, for the Ns x Nt SC matrix
%   (Ns source pixels by Nt target pixels), the length of the shortest path
%   from each source to each target and its number of edges.
%
%   The graph is square and directed. Its nodes are the Nt target pixels; the
%   Ns sources must be targets 1..Ns in the same order (as for the 2,712
%   ipsilateral sources against the targets [ipind; cpind]). Node i (i <= Ns)
%   has an edge to every target j with SC(i,j) > 0; nodes Ns+1..Nt have no
%   outgoing edges (no injections there), so a path can pass only through
%   source pixels. Unlike sfc.sc_path_length, whose graph links sources to
%   targets only and so returns the direct edge, a path here may pass through
%   any number of intermediate source pixels.
%
%   Edge lengths (as sfc.sc_path_length):
%     'Transform' 'log' (default): -log(max(w,EPS)/max(w)); the strongest edge
%                 has length 0
%                 'reciprocal'     : 1./max(w,EPS)
%     'EPS'       1e-12
%
%   Algorithm: Floyd-Warshall over the Ns possible intermediate nodes, on the
%   Ns x Nt block. The diagonal (source i to target i) is the shortest cycle
%   through i, not 0. hops counts edges (1 = the direct edge).
%   Checked against MATLAB's distances (Dijkstra) and BCT's distance_wei_floyd
%   in tests/test_sc_shortest_paths.m.
%
%   Added 2026-11-09.
%   Not used by the pipeline.

p = inputParser;
addParameter(p,'Transform','log',@(x) any(strcmpi(x,{'log','reciprocal'})));
addParameter(p,'EPS',1e-12,@isnumeric);
parse(p,varargin{:});
tr = lower(p.Results.Transform);
epsv = p.Results.EPS;

W = double(SC);
[Ns,Nt] = size(W);
assert(Ns <= Nt,'Sources must be the first Ns targets: Ns <= Nt');
assert(all(W(:) >= 0 | isnan(W(:))),'SC must be nonnegative');
edge = W > 0;   % NaN and 0: no edge

PL = inf(Ns,Nt);
switch tr
    case 'log'
        m = max(W(edge));
        PL(edge) = -log(max(W(edge),epsv)/m);
    case 'reciprocal'
        PL(edge) = 1./max(W(edge),epsv);
end
hops = double(edge);

for k = 1:Ns
    cand = PL(:,k) + PL(k,:);   % i -> k -> j; column k and row k do not change at step k
    better = cand < PL;
    if any(better,'all')
        PL(better) = cand(better);
        hk = hops(:,k) + hops(k,:);
        hops(better) = hk(better);
    end
end
hops(isinf(PL)) = 0;
end
