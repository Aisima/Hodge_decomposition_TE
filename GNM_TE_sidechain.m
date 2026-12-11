%% ========================================================================
%  dGNM TRANSFER-ENTROPY FLUX ON A SIDE-CHAIN-CENTROID CONTACT GRAPH
%  ------------------------------------------------------------------------
%  Stage 1 of the Hodge-decomposition pipeline. Builds a dynamic Gaussian
%  Network Model from a single structure, forms the side-chain-centroid
%  contact graph (Kirchhoff, default cutoff 7.5 A), and computes the
%  pairwise transfer entropy T_{i->j} between residues.
%
%  Leaves in the workspace, for hodge_decomposition.m to consume:
%      TrMut      NxN rectified TE matrix, TrMut(i,j) = T_{i->j}
%      Kirchhoff  GNM Kirchhoff / contact matrix (off-diag -1 = contact)
%      X, Y, Z    Calpha coordinates
%      atomno     number of residues N
%      resLabels, resSeq, chainID, pdb_id   residue identifiers
%
%  Set the PDB id on the getpdb line below (or switch to pdbread for a
%  local file), run this script, then run hodge_decomposition.m.
%
%  Hacisuleyman, 2026
%% ========================================================================

%clear all
%close all
% %tic
diary 8EBZ.txt

STR = getpdb(['8EBZ']);
mdl = 1;

% --- include modified amino-acid residues (stored as HETATM) as nodes -----
%  getpdb/pdbread put modified residues in HeterogenAtom, not Atom, so they
%  are otherwise dropped. e.g. CSO (S-hydroxycysteine, oxidised Cys51) in 8EBZ.
modAA = {'CSO','MSE','SEP','TPO','PTR','CME','OCS','CSD','KCX','MLY','M3L','HIC','CAS','CGU'};
if isfield(STR.Model(mdl),'HeterogenAtom') && ~isempty(STR.Model(mdl).HeterogenAtom)
    het  = STR.Model(mdl).HeterogenAtom;
    keep = ismember({het.resName}, modAA);
    if any(keep)
        STR.Model(mdl).Atom = [STR.Model(mdl).Atom, het(keep)];
        % re-sort atoms into residue order (stable within each residue); chain A only
        A = STR.Model(mdl).Atom;
        [~,ord] = sortrows([[A.resSeq].', (1:numel(A)).'], [1 2]);
        STR.Model(mdl).Atom = A(ord);
    end
end

% -------------------------------------------------------------------------% Change models if you have an NMR structure
%STR = pdbread('/Users/achatzis/Desktop/scripts/chat_vps45_stx16.pdb');
%atomid1=find(strcmp({STR.Model(mdl).Atom.AtomName},'CA') & strcmp({STR.Model(mdl).Atom.chainID},'A'));
atomid1=find(strcmp({STR.Model(mdl).Atom.AtomName},'CA') & strcmp({STR.Model(mdl).Atom.chainID},'A') & ismember({STR.Model(mdl).Atom.altLoc}, {'',' ','A'}));

atomid = [atomid1];

%Extract x,y,z coordinates of Ca atoms
X=struct('X', {STR.Model(mdl).Atom(atomid).X});
Y=struct('Y', {STR.Model(mdl).Atom(atomid).Y});
Z=struct('Z', {STR.Model(mdl).Atom(atomid).Z});
X= [X.X]';
Y= [Y.Y]';
Z= [Z.Z]';

atomno = length(atomid);

% -------- cutoff for the Calpha graph (kept for reference / robustness runs) --
if atomno < 250;
    sc_cutoff = 7.5;
else;
    sc_cutoff = 9.5;

end

% ========================================================================
%  SIDE-CHAIN-CENTROID CONTACT MAP
%  ------------------------------------------------------------------------
%  The GNM dynamics and every 3D coordinate downstream still use the Calpha
%  positions (X,Y,Z).  ONLY the contact graph (Kirchhoff) is rebuilt here:
%  each residue's node for contact purposes is the mean coordinate of its
%  side-chain heavy atoms.  Glycine has no side chain, so it uses a virtual
%  C-beta reconstructed from the backbone N-CA-C (Tien et al. idealised
%  geometry); a residue with a real CB but no other side-chain density uses
%  that CB; a residue with no usable atoms falls back to its Calpha.
%
%  Centroids of contacting residues sit closer than their Calphas, so the
%  contact cutoff is SHORTER than the ~8 A Calpha cutoff.  Retune sc_cutoff
%  if the reported mean contact number drifts far from the Calpha-graph value.
% ========================================================================
sc_cutoff = 7.5;          % Angstrom, side-chain-centroid contact cutoff

atoms   = STR.Model(mdl).Atom;
aName   = {atoms.AtomName};
aChain  = {atoms.chainID};
aResSeq = [atoms.resSeq];
aAltLoc = {atoms.altLoc};
aX = [atoms.X];  aY = [atoms.Y];  aZ = [atoms.Z];
backbone = {'N','CA','C','O','OXT'};

Xsc = zeros(atomno,1);  Ysc = zeros(atomno,1);  Zsc = zeros(atomno,1);
for a = 1:atomno
    ca  = atomid(a);
    %sel = strcmp(aChain, aChain{ca}) & (aResSeq == aResSeq(ca));   % all atoms of this residue
    sel = strcmp(aChain, aChain{ca}) & (aResSeq == aResSeq(ca)) & ismember(aAltLoc, {'',' ','A'});   % one conformation per residue
    nm  = aName(sel);
    rx  = aX(sel);  ry = aY(sel);  rz = aZ(sel);

    % hydrogens: any atom name of the form (optional digits)H...  ; no heavy
    % side-chain atom name starts with H, so this is safe for standard residues
    isH    = ~cellfun(@isempty, regexp(nm, '^[0-9]*H', 'once'));
    isSide = ~ismember(nm, backbone) & ~isH;

    if any(isSide)                                   % normal residue: side-chain centroid
        Xsc(a) = mean(rx(isSide));
        Ysc(a) = mean(ry(isSide));
        Zsc(a) = mean(rz(isSide));
    else
        icb = find(strcmp(nm,'CB'), 1);
        if ~isempty(icb)                             % has a real C-beta
            Xsc(a) = rx(icb);  Ysc(a) = ry(icb);  Zsc(a) = rz(icb);
        else                                         % glycine / no side chain -> virtual CB
            iN = find(strcmp(nm,'N'),1);
            iCA= find(strcmp(nm,'CA'),1);
            iC = find(strcmp(nm,'C'),1);
            if ~isempty(iN) && ~isempty(iCA) && ~isempty(iC)
                Nc  = [rx(iN),  ry(iN),  rz(iN)];
                CAc = [rx(iCA), ry(iCA), rz(iCA)];
                Cc  = [rx(iC),  ry(iC),  rz(iC)];
                b = CAc - Nc;  c = Cc - CAc;  v = cross(b,c);
                CB = -0.58273431*v + 0.56802827*b - 0.54067466*c + CAc;
                Xsc(a) = CB(1);  Ysc(a) = CB(2);  Zsc(a) = CB(3);
            else                                     % last resort: Calpha
                Xsc(a) = X(a);  Ysc(a) = Y(a);  Zsc(a) = Z(a);
            end
        end
    end
end

%Get Kirchhoff Matrix (contacts from side-chain centroids Xsc,Ysc,Zsc)
Kirchhoff=zeros(atomno,atomno);
dist=[];
for i=1:atomno;
    for j=1:atomno;
        d = sqrt((Xsc(i)-Xsc(j))^2 + (Ysc(i)-Ysc(j))^2 + (Zsc(i)-Zsc(j))^2);
        if d<=sc_cutoff;
            Kirchhoff(i,j)=-1;
        else
            Kirchhoff(i,j)=0;
        end
        dist(i,j)=d;
    end
    Kirchhoff(i,i)=0;
    Kirchhoff(i,i)=-sum(Kirchhoff(i,:));
end

fprintf('Side-chain contact graph: cutoff=%.1f A | %d edges | mean %.1f contacts/residue\n', ...
        sc_cutoff, nnz(Kirchhoff==-1)/2, mean(diag(Kirchhoff)));
	
[U1,L1,Ut1]=svd(Kirchhoff);
InvL=pinv(L1);
l=diag(L1);
InvKirchhoff=U1*InvL*U1';

CellAijk=cell(atomno,1);
for k=1:atomno;
    if l(k)>0.01;
        CellAijk{k}=((U1(:,k)*U1(:,k)')./l(k));  %Covariance/mode
    else
        CellAijk{k}=zeros(atomno,atomno);
    end
end
% %% ---- per-residue GNM autocorrelation, 1/e relaxation time ----
nz  = l > 1e-8;
lam = l(nz);                 % nonzero eigenvalues (column)
V   = U1(:,nz);              % eigenvectors (residues x modes)
w2  = V.^2;                  % (u_{k,i})^2
N=atomno;
t   = linspace(0, 5, 2000);  % fine time grid so the 1/e crossing is well resolved
den = w2 * (1 ./ lam);                 % residues x 1   (C_i(0) normalizer)
C   = (w2 * (exp(-lam * t) ./ lam)) ./ den;   % residues x time, C(:,1)=1

% 1/e crossing per residue (first time C_i drops to 1/e)
tau_e = nan(N,1);
thr = 1/exp(1);
for r = 1:N
    k = find(C(r,:) <= thr, 1, 'first');
    if isempty(k)
        tau_e(r) = t(end);                 % never decayed within window -> widen t
    elseif k == 1
        tau_e(r) = t(1);
    else
        % linear interpolation between t(k-1) and t(k) for the exact crossing
        c1 = C(r,k-1); c2 = C(r,k);
        tau_e(r) = t(k-1) + (thr - c1)*(t(k)-t(k-1))/(c2 - c1);
    end
end
fprintf('1/e tau: mean=%.3g  median=%.3g  range=[%.3g, %.3g]\n', ...
        mean(tau_e), median(tau_e), min(tau_e), max(tau_e));
%%
%%Main calculation part
TT= cell(1,1);  % cell to deposit all Transfer Entropy matrices, if many tau's will be used
taus = median(tau_e);
for u=1:length(taus);
    Ti=zeros(atomno,atomno); %Transfer information NxN matrix re-calculated for each tau
    tau=taus(u);
    for i=1:atomno;
        for j=i+1:atomno;
            %for Tij
            aEk=cellfun(@(x) x(j,j),CellAijk);
            bEk=cellfun(@(y) y(i,j),CellAijk);
            aEk = arrayfun(@(x,y)(x*exp(-y*tau)),aEk,l);
            bEk = arrayfun(@(z,w)(z*exp(-w*tau)),bEk,l);
            a= (InvKirchhoff(j,j)^2)-sum(aEk)^2;
            b= (InvKirchhoff(i,i)*InvKirchhoff(j,j)^2);
            c= 2*(InvKirchhoff(i,j))*sum(aEk)*sum(bEk);
            d= -(((sum(bEk)^2)+(InvKirchhoff(i,j)^2))*(InvKirchhoff(j,j)))-((sum(aEk)^2)*InvKirchhoff(i,i));
            f= InvKirchhoff(j,j);
            g= (InvKirchhoff(i,i)*InvKirchhoff(j,j))-(InvKirchhoff(i,j)^2);
            Ti(i,j)=(0.5*log(a))-(0.5*log(b+c+d))-(0.5*log(f))+(0.5*log(g));    
            %For Tji
            aEk=cellfun(@(x) x(i,i),CellAijk);
            bEk=cellfun(@(y) y(j,i),CellAijk);
            aEk = arrayfun(@(x,y)(x*exp(-y*tau)),aEk,l);
            bEk = arrayfun(@(z,w)(z*exp(-w*tau)),bEk,l);
            a= (InvKirchhoff(i,i)^2)-sum(aEk)^2;
            b= (InvKirchhoff(j,j)*InvKirchhoff(i,i)^2);
            c= 2*(InvKirchhoff(j,i))*sum(aEk)*sum(bEk);
            d= -(((sum(bEk)^2)+(InvKirchhoff(j,i)^2))*(InvKirchhoff(i,i)))-((sum(aEk)^2)*InvKirchhoff(j,j));
            f= InvKirchhoff(i,i);
            g= (InvKirchhoff(j,j)*InvKirchhoff(i,i))-(InvKirchhoff(j,i)^2);
            Ti(j,i)=(0.5*log(a))-(0.5*log(b+c+d))-(0.5*log(f))+(0.5*log(g));    
        end
    end
    TrMut=Ti;
    TrMut(1:atomno+1:end) = 0;
    TrMut(TrMut<0)=0;  % Information can't be negative
    TT{u,1}=TrMut;
    TrMut(isnan(TrMut))=0;
    Difference(u,:) = sum(TrMut-TrMut',2); % sum of Tij(tau)-Tji(tau)
end

%% ===== RESIDUE LABELS AND OUTPUTS FOR HODGE DECOMPOSITION =====
% TrMut (NxN transfer-entropy matrix, TrMut(i,j)=T_{i->j}) and Kirchhoff are
% now in the workspace. hodge_decomposition.m also expects these:
resSeq  = cell2mat({STR.Model(mdl).Atom(atomid).resSeq});
chainID = {STR.Model(mdl).Atom(atomid).chainID};
resLabels = arrayfun(@(i) sprintf('%s:%d', chainID{i}, resSeq(i)), ...
            1:length(atomid), 'UniformOutput', false);
pdb_id  = STR.Header.idCode;

% Net transfer entropy out of each residue (source score)
NetTE = sum(TrMut - TrMut',2);

diary off
% Next: run hodge_decomposition.m (reuses TrMut, Kirchhoff, X, Y, Z, atomno,
% resLabels, resSeq, chainID, pdb_id from this workspace).
