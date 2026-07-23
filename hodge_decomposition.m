%% ========================================================================
%  HODGE DECOMPOSITION OF THE GNM TRANSFER-ENTROPY FLUX
%  ------------------------------------------------------------------------
%  Decomposes the net transfer-entropy edge flow on the residue graph into
%  three L2-orthogonal components (combinatorial Hodge theory):
%
%      f  =  grad(phi)   +   curl*(psi)   +   harmonic
%            \_________/     \__________/     \________/
%             GRADIENT          CURL           HARMONIC
%          source->sink      local 3-clique   circulation around
%          hierarchy         circulation      functional loops/holes
%
%  HARMONIC is only physically meaningful on the CONTACT graph (its loops
%  are real topological holes). On 'tetop' the loops are kNN artifacts, so
%  ALL harmonic output (report, figure, PyMOL) is suppressed automatically.
%  GRADIENT / source-sink ranking is valid on both substrates.
%
%  RUN THIS AFTER YOUR TE SCRIPT. It reuses from the workspace:
%      TrMut      (NxN rectified TE matrix, TrMut(i,j) = T_{i->j})
%      Kirchhoff  (GNM Kirchhoff/contact matrix, off-dciag = -1 for contacts)
%      X, Y, Z    (Calpha coordinates)
%      atomno     (number of residues N)
%      resLabels, resSeq, chainID, pdb_id
%
%  Hacisuleyman, 2026
%% ========================================================================

%% ---------------------------- PARAMETERS --------------------------------
diary hodge_6MNX.txt
graph_mode  = 'contact';     % 'contact' vverdis-> edges = GNM contacts (needed for HARMONIC)
                           % 'tetop'   -> edges = each node's top-k |netTE| partners
                           %              (good for GRADIENT; harmonic suppressed)
te_topk     = 8;           % used only for 'tetop'
n_perm      = 500;         % permutations for the gradient-fraction null test
topN        = 10;          % how many top source/sink/loop residues to list
harm_q      = 0.90;        % quantile threshold for "strong" harmonic edges in plots
write_pml   = true;        % also emit a PyMOL script coloring residues by potential

%% --------------------------- 0. SANITY ----------------------------------
assert(exist('TrMut','var')==1 && exist('Kirchhoff','var')==1, ...
    'Run your TE script first: TrMut and Kirchhoff must be in the workspace.');
N = atomno;
netTEmat = TrMut - TrMut.';            % netTEmat(i,j) = T_{i->j} - T_{j->i}
netout   = sum(netTEmat, 2);           % Nx1 : net info OUT of residue i (source score)
if ~exist('pdb_id','var') || isempty(pdb_id), pdb_id = 'protein'; end

%% --------------------------- 1. ADJACENCY -------------------------------
switch lower(graph_mode)
    case 'contact'
        Adj = (Kirchhoff == -1);                       % logical contact graph
    case 'tetop'
        W   = abs(netTEmat);
        Adj = false(N);
        for i = 1:N
            [~, ord] = sort(W(i,:), 'descend');
            Adj(i, ord(1:min(te_topk, N-1))) = true;
        end
    otherwise
        error('graph_mode must be ''contact'' or ''tetop''.');
end
Adj = Adj | Adj.';  Adj(1:N+1:end) = false;            % symmetric, no self-loops

% Harmonic is only physically interpretable on the contact (geometric) graph.
harmonic_valid = strcmpi(graph_mode, 'contact');
if ~harmonic_valid
    warning(['graph_mode=''%s'': the harmonic component and beta_1 are NOT ' ...
             'physically meaningful on a non-contact graph (loops are kNN ' ...
             'artifacts, not real holes). Harmonic output suppressed. ' ...
             'Use graph_mode=''contact'' for harmonic analysis.'], graph_mode);
end

%% --------------------- 2. EDGES (oriented i<j) --------------------------
[ii, jj] = find(triu(Adj, 1));
edges = [ii, jj];                 nE = size(edges, 1);
Emap  = sparse(edges(:,1), edges(:,2), 1:nE, N, N);    % (i,j)->edge index, i<j

%% ----------------------- 3. TRIANGLES (3-cliques) -----------------------
triListI = []; triListJ = []; triListK = [];
for e = 1:nE
    i = edges(e,1);  j = edges(e,2);
    ks = find(Adj(i,:) & Adj(j,:));     % common neighbours of i and j
    ks = ks(ks > j);                    % enforce i < j < k (each triangle once)
    triListI = [triListI; repmat(i, numel(ks), 1)]; %#ok<AGROW>
    triListJ = [triListJ; repmat(j, numel(ks), 1)]; %#ok<AGROW>
    triListK = [triListK; ks(:)];                    %#ok<AGROW>
end
tris = [triListI, triListJ, triListK];   nT = size(tris, 1);

%% ----------------------- 4. BOUNDARY OPERATORS --------------------------
% Gradient / incidence  G : nE x N,  (G*phi)(e=(i,j)) = phi(j) - phi(i)
G = sparse([1:nE, 1:nE].', [edges(:,1); edges(:,2)], ...
           [-ones(nE,1); ones(nE,1)], nE, N);
% Curl  C : nT x nE,  triangle (i,j,k): +e(i,j) +e(j,k) -e(i,k)
if nT > 0
    eIJ = full(Emap(sub2ind([N N], tris(:,1), tris(:,2))));
    eJK = full(Emap(sub2ind([N N], tris(:,2), tris(:,3))));
    eIK = full(Emap(sub2ind([N N], tris(:,1), tris(:,3))));
    C = sparse(repmat((1:nT).',3,1), [eIJ; eJK; eIK], ...
               [ones(nT,1); ones(nT,1); -ones(nT,1)], nT, nE);
else
    C = sparse(0, nE);
end

%% ------------------------- 5. EDGE FLOW ---------------------------------
f = netTEmat(sub2ind([N N], edges(:,1), edges(:,2)));   % nE x 1 net TE per edge

%% --------------------- 6. HODGE DECOMPOSITION ---------------------------
L0 = full(G.' * G);                       % graph Laplacian (== unweighted Kirchhoff)
have_lsq = exist('lsqminnorm','file')==2; % R2017b+

phi    = solveMinNorm(L0, G.'*f, have_lsq);  % node potential (gradient potential)
phi    = phi - mean(phi);
f_grad = G * phi;

if nT > 0
    CCt    = full(C * C.');
    psi    = solveMinNorm(CCt, C*f, have_lsq);
    f_curl = C.' * psi;
else
    f_curl = zeros(nE, 1);
end
f_harm = f - f_grad - f_curl;

% energies and fractions
Et = f.'*f;  Eg = f_grad.'*f_grad;  Ec = f_curl.'*f_curl;  Eh = f_harm.'*f_harm;
frac = [Eg, Ec, Eh] / Et;                 % [gradient curl harmonic]

% first Betti number (dimension of the harmonic space = #independent loops)
beta1 = nE - rank(L0) - (nT>0)*rank(full(C));   % rank(L0)=N-#components

%% --------------------- 7. PER-RESIDUE SUMMARIES -------------------------
hv = abs(f_harm); cv = abs(f_curl); gv = abs(f_grad);
harm_strength = accumarray([edges(:,1); edges(:,2)], [hv; hv], [N 1]);
curl_strength = accumarray([edges(:,1); edges(:,2)], [cv; cv], [N 1]);
grad_strength = accumarray([edges(:,1); edges(:,2)], [gv; gv], [N 1]);

% sources / sinks from the potential:  LOW phi = SOURCE, HIGH phi = SINK
[~, ord_phi] = sort(phi, 'ascend');
src_idx = ord_phi(1:min(topN,N));            % most negative phi -> sources
snk_idx = ord_phi(end:-1:max(1,end-topN+1)); % most positive phi -> sinks
[~, ord_h]   = sort(harm_strength, 'descend');
loop_idx = ord_h(1:min(topN,N));             % residues threading harmonic loops

% internal consistency: sources (low phi) should have high net-out TE
rho = corr(phi, netout, 'type', 'Spearman');

%% ----------------------- 8. PERMUTATION NULL ----------------------------
% Is the flow more GRADIENT-like (hierarchical) than a randomly reshuffled flow?
perm_grad = zeros(n_perm,1);
for p = 1:n_perm
    fp   = f(randperm(nE));
    phip = solveMinNorm(L0, G.'*fp, have_lsq);
    fgp  = G*phip;
    perm_grad(p) = (fgp.'*fgp) / (fp.'*fp);
end
pval_grad = (1 + sum(perm_grad >= frac(1))) / (1 + n_perm);

%% --------------------------- 9. REPORT ----------------------------------
fprintf('\n=================== HODGE DECOMPOSITION OF TE FLUX ===================\n');
fprintf('Structure: %s   |  graph: %s   N=%d  edges=%d  triangles=%d\n', ...
        pdb_id, graph_mode, N, nE, nT);
if harmonic_valid
    fprintf('Harmonic space dimension (beta_1, # independent loops): %d\n', beta1);
else
    fprintf('Harmonic space dimension: SUPPRESSED (non-contact graph)\n');
end
fprintf('---------------------------------------------------------------------\n');
fprintf('ENERGY SPLIT (fraction of total flow):\n');
fprintf('   GRADIENT (source->sink hierarchy) : %6.1f %%\n', 100*frac(1));
fprintf('   CURL     (local 3-clique loops)   : %6.1f %%\n', 100*frac(2));
if harmonic_valid
    fprintf('   HARMONIC (global functional loops): %6.1f %%\n', 100*frac(3));
else
    fprintf('   HARMONIC : suppressed (non-contact graph)\n');
end
fprintf('Gradient-fraction permutation test : p = %.4f  (obs=%.3f, null mean=%.3f)\n', ...
        pval_grad, frac(1), mean(perm_grad));
fprintf('Spearman corr(phi, net-out TE) = %+.3f  (expect NEGATIVE: low phi = source)\n', rho);

fprintf('\n--- TOP %d INFORMATION SOURCES (most negative potential) ---\n', numel(src_idx));
fprintf('%-6s %-12s %-10s %-10s\n','idx','Chain:Res','phi','netOutTE');
for r = src_idx.'
    fprintf('%-6d %-12s %-10.4f %-10.4f\n', r, resLabels{r}, phi(r), netout(r));
end
fprintf('\n--- TOP %d INFORMATION SINKS (most positive potential) ---\n', numel(snk_idx));
fprintf('%-6s %-12s %-10s %-10s\n','idx','Chain:Res','phi','netOutTE');
for r = snk_idx.'
    fprintf('%-6d %-12s %-10.4f %-10.4f\n', r, resLabels{r}, phi(r), netout(r));
end
if harmonic_valid
    fprintf('\n--- TOP %d HARMONIC-LOOP RESIDUES (circulation around functional holes) ---\n', numel(loop_idx));
    fprintf('%-6s %-12s %-10s\n','idx','Chain:Res','harmStrength');
    for r = loop_idx.'
        fprintf('%-6d %-12s %-10.4f\n', r, resLabels{r}, harm_strength(r));
    end
else
    fprintf('\n--- HARMONIC-LOOP RESIDUES: suppressed (run graph_mode=''contact'') ---\n');
end
fprintf('=====================================================================\n\n');

%% -------------------------- 10. FIGURES ---------------------------------
% Panel A: energy split bar | Panel B: phi profile | Panel C: phi on 3D
figure('Position',[80 80 1500 460],'Name','Hodge decomposition of TE flux');

subplot(1,3,1);
b = bar(100*frac, 'FaceColor','flat'); b.CData = [0.20 0.45 0.80; 0.95 0.65 0.15; 0.30 0.70 0.35];
set(gca,'XTickLabel',{'Gradient','Curl','Harmonic'}); ylabel('% of total TE flow');
if harmonic_valid
    title(sprintf('Flow composition  (\\beta_1=%d, p_{grad}=%.3f)', beta1, pval_grad));
else
    title(sprintf('Flow composition  (harmonic suppressed, p_{grad}=%.3f)', pval_grad));
end
for k=1:3, text(k,100*frac(k)+1,sprintf('%.1f%%',100*frac(k)),'HorizontalAlignment','center'); end
ylim([0 max(100*frac)+8]);

subplot(1,3,2);
plot(1:N, phi, 'k-', 'LineWidth', 0.6); hold on;
scatter(src_idx, phi(src_idx), 50, [0.20 0.45 0.80], 'filled');   % sources
scatter(snk_idx, phi(snk_idx), 50, [0.80 0.20 0.20], 'filled');   % sinks
yline(0,':');
xlabel('Residue index'); ylabel('Allosteric potential \phi');
title('Gradient potential (blue=source, red=sink)');

subplot(1,3,3);
scatter3(X, Y, Z, 45, phi, 'filled'); hold on;
plot3(X, Y, Z, '-', 'Color',[0.8 0.8 0.8], 'LineWidth',0.4);
colormap(gca, coolwarm()); cb = colorbar; cb.Label.String='\phi (source - / sink +)';
axis equal; view(40,25);
title('Communication potential on structure');

exportgraphics(gcf, sprintf('hodge_overview_%s.pdf', pdb_id), 'ContentType','vector');

% Panel: harmonic circulation on the structure (ONLY valid on contact graph)
if harmonic_valid
    figure('Position',[120 120 760 640],'Name','Harmonic circulation (functional loops)');
    plot3(X, Y, Z, '-', 'Color',[0.85 0.85 0.85], 'LineWidth',0.4); hold on;
    thr = quantile(hv, harm_q);
    for e = 1:nE
        if hv(e) >= thr
            i = edges(e,1); j = edges(e,2);
            lw = 1 + 5*(hv(e)/max(hv));
            plot3([X(i) X(j)], [Y(i) Y(j)], [Z(i) Z(j)], '-', ...
                  'Color',[0.55 0.10 0.55], 'LineWidth', lw);
        end
    end
    scatter3(X(loop_idx), Y(loop_idx), Z(loop_idx), 90, [0.55 0.10 0.55], 'filled');
    axis equal; view(40,25);
    title(sprintf('Top %d%% harmonic-flow edges (loop circulation)', round(100*(1-harm_q))));
    exportgraphics(gcf, sprintf('hodge_harmonic_%s.pdf', pdb_id), 'ContentType','vector');
end

%% ----------------------- 11. OPTIONAL PyMOL -----------------------------
% Colors residues by potential phi (valid on both graphs). Harmonic-loop
% spheres are written only when the graph is 'contact'.
if write_pml
    pml = sprintf('hodge_%s.pml', pdb_id);
    fid = fopen(pml,'w');
    if isfile(sprintf('%s.pdb',pdb_id))
        fprintf(fid,'load %s.pdb, %s\n', pdb_id, pdb_id);
    else
        fprintf(fid,'fetch %s, async=0\n', lower(pdb_id));
    end
    fprintf(fid,'remove solvent\nhide everything\nshow cartoon\nbg_color white\n');
    fprintf(fid,'set cartoon_transparency, 0.2\n');
    % write phi into the b-factor column, then spectrum-color by it
    fprintf(fid,'alter all, b=0.0\n');
    for r = 1:N
        fprintf(fid,'alter (chain %s and resi %d), b=%.5f\n', chainID{r}, resSeq(r), phi(r));
    end
    fprintf(fid,'spectrum b, blue_white_red\n');     % blue=source(low) red=sink(high)
    fprintf(fid,'rebuild\n');
    % harmonic-loop residues as orange spheres (contact graph only)
    if harmonic_valid
        sel = strjoin(arrayfun(@(r) sprintf('(chain %s and resi %d)',chainID{r},resSeq(r)), ...
                      loop_idx.', 'UniformOutput',false), ' or ');
        fprintf(fid,'select harmonic_loops, (%s) and name CA\n', sel);
        fprintf(fid,'show spheres, harmonic_loops\nset sphere_scale,0.6,harmonic_loops\n');
        fprintf(fid,'color orange, harmonic_loops\n');
    end
    fprintf(fid,'orient\nsave hodge_%s.pse\n', pdb_id);
    fclose(fid);
    fprintf('PyMOL script written: %s\n', pml);
end

% expose key results in the workspace for downstream / evolution overlay
hodge.phi = phi; hodge.frac = frac; hodge.beta1 = beta1;
hodge.f = f; hodge.f_grad = f_grad; hodge.f_curl = f_curl; hodge.f_harm = f_harm;
hodge.edges = edges; hodge.tris = tris; hodge.harm_strength = harm_strength;
hodge.src_idx = src_idx; hodge.snk_idx = snk_idx; hodge.loop_idx = loop_idx;
hodge.pval_grad = pval_grad; hodge.harmonic_valid = harmonic_valid;
hodge.graph_mode = graph_mode;
fprintf('All results stored in struct ''hodge''.\n');

%% ========================= LOCAL FUNCTIONS ==============================
function x = solveMinNorm(A, b, have_lsq)
% minimum-norm least-squares solve for rank-deficient symmetric A
    if have_lsq
        x = lsqminnorm(A, b);
    else
        x = pinv(A) * b;
    end
end

function cm = coolwarm()
% simple blue-white-red diverging colormap
    n = 256; t = linspace(0,1,n).';
    cm = [min(1,0.2+1.6*t), 1-abs(2*t-1), min(1,1.8-1.6*t)];
    cm = max(0,min(1,cm));
end
diary off