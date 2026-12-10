function[output_RASCI] = rasci(param_RASCI)

%{
Run RASCI calculation given the input parameters.

Store calculation output of lowest few states in structure array including:
- en        : total & relative energies (in ascending order)
- state     : Slater determinant info (inc. weight, coeffs in descending order of weight)
- eigenvec  : eigenvectors (in ordering of RAS binary strings)
- string_ab : basis set of RAS binary strings
- spin_info : spin multiplicty info
- set_info  : info on all sets of (alpha,beta) spin pairs (see 'ras_binstrings_ab.m')
- infostring: string indicating RASCI calculation type and info
- debug_out : debug info of Hamiltonian matrix elements (if debug flag is enabled)
- fcifile   : filename of FCIDUMP read
- param     : metadata of RASCI input variables & parameters
- date      : metadata of calculation date & time

If save flag is enabled, save calculation output as: string(prefix)+string(infostring).mat
%}

% Unpack initial variables
prefix        = param_RASCI.prefix;
norb          = param_RASCI.norb;
nelec_CAS     = param_RASCI.nelec_CAS;
maxH          = param_RASCI.maxH;
maxE          = param_RASCI.maxE;
nstate        = param_RASCI.nstate;
fcifile       = param_RASCI.fcifile;
flag_truncate = param_RASCI.flag_truncate;
flag_save     = param_RASCI.flag_save;
flag_sparse   = param_RASCI.flag_sparse;
if flag_truncate
  Nord        = param_RASCI.Nord;
end

% Error printout
if flag_truncate && (Nord >= maxH + maxE)
  error('Nord >= maxH + maxE')
end

% Print RASCI run info
print_info(param_RASCI);

% Extract integrals from FCIDUMP file
disp('Open ' + string(fcifile) + ' file')
[core, e1, e2] = parse_FCIDUMP_real_nosym(string(fcifile), sum(norb));

% Generate all allowed combinations of Slater determinants
[string_ab, set_info] = ras_binstrings_ab(param_RASCI);
ndet = size(string_ab,1);
disp('Number of Slater determinants = ' + string(ndet))

% Generate diagonal Hamiltonian terms
tic
disp('Generate diagonal terms')
[hdiag, debug_out] = ham_diag(param_RASCI, string_ab, e1, e2);
toc

% Generate Hamiltonian matrix
tic
if flag_sparse
else
  disp('Generate Hamiltonian matrix')
  [hoff, debug_out] = ham_offdiag_half(param_RASCI, string_ab, set_info, e1, e2);
  htotal = hoff + transpose(hoff);
  for i = 1:ndet
    htotal(i,i) = hdiag(i);
  end
end
toc

% Get eigenvalues and eigenvectors of lowest few states.
% Sort in ascending energy order.
nstate = min(nstate, ndet); % Adjust max number of states
[V, D] = eigs(htotal, nstate);
[eigenval, ind] = sort(diag(D));
eigenvec = V(:,ind);

% Print energies in eV
Ha2eV = 27.2114; % Hartree to eV
en = zeros(nstate,2);
for i = 1:nstate
  en(i,1) = (eigenval(i) + core)*Ha2eV;        % Total energies
  en(i,2) = (eigenval(i) - eigenval(1))*Ha2eV; % Relative energies (wrt. ground state)
end

% For each state, print few highest weight Slater determinants and their info.
% Sort in descending order of weight=|coeff|^2
nslater = min(50, size(V,1)); % Adjust max number of determinants
for i = 1:nstate
  iter = 'state'+ string(i);
  [w, ind_v] = sort(eigenvec(:,i).^2,'descend');
  state.(iter).weight = w(1:nslater);
  state.(iter).coeff = [];
  state.(iter).slater = [];
  for j = 1:nslater
    state.(iter).coeff = [state.(iter).coeff; eigenvec(ind_v(j),i)];
    state.(iter).slater = [state.(iter).slater; bin2array_ab(param_RASCI, string_ab(ind_v(j),:))];
  end
end

% Assign spin multiplicity of states using reference determinant
% Limited to n(alpha) - n(beta) = 0 or 1
cutoff = 10^-9;
if nelec_CAS(1) == nelec_CAS(2) % Singlet or triplet
  spin_info.singlet = [];
  spin_info.triplet = [];
  state.spin = zeros(nstate,1);
  for i = 1:nstate
    if abs(eigenvec(1, i)) >= cutoff
      spin_info.singlet(end+1) = i;
      state.spin(i) = 1;
    else
      spin_info.triplet(end+1) = i;
      state.spin(i) = 3;
    end
  end
elseif nelec_CAS(1) - nelec_CAS(2) == 1 % Doublet or quadruplet
  spin_info.doublet    = [];
  spin_info.quadruplet = [];
  state.spin = zeros(nstate,1);
  for i = 1:nstate
    if abs(eigenvec(1, i)) >= cutoff
      spin_info.doublet(end+1) = i;
      state.spin(i) = 2;
    else
      spin_info.quadruplet(end+1) = i;
      state.spin(i) = 4;
    end
  end
end

% Define infostring
nelec_a  = norb(1) + nelec_CAS(1);
nelec_b  = norb(1) + nelec_CAS(2);
nelec_ab = nelec_a + nelec_b;
% String to indicate CAS size and electron count
if norb(2) == 0
  casstring = '_emptyCAS';
else
  casstring = '_CAS_' + string(sum(nelec_CAS)) + '_' + string(norb(2));
end
% String to indicate calculate type for nH and nE
if flag_truncate
  calc_type = '_maxH_' + string(maxH) + '_maxE_' + string(maxE) + '_order' + string(Nord);
elseif norb(2) == sum(norb)
  calc_type = '';
else
  calc_type = '_maxH_' + string(maxH) + '_maxE_' + string(maxE);
end
infostring = '_RASCI_' + string(nelec_ab) + '_RAS1_' + string(norb(1)) + ...
	     '_RAS2_' + string(norb(3)) + string(casstring) + string(calc_type);

% Store output into structure array
output_RASCI.en         = en;
output_RASCI.state      = state;
output_RASCI.eigenvec   = eigenvec;
output_RASCI.string_ab  = string_ab;
output_RASCI.spin_info  = spin_info;
output_RASCI.set_info   = set_info;
output_RASCI.infostring = infostring;
output_RASCI.debug_out  = debug_out;
% Store metadata
output_RASCI.meta.param = param_RASCI;
output_RASCI.meta.date  = datetime('now');

% Save file
if flag_save
  savefile = string(prefix) + string(infostring);
  save(savefile, 'output_RASCI');
end
