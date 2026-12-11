function[natorb_lcao, occ_num] = gen_natorb_LCAO(param_PP, output_RASCI)

%{
Calculate the spin-traced state 1-particle RDM and diagonalize.
Then output the natural orbitals in terms of LCAO and respective occupation numbers.
Sort the natural orbitals in descending occupation number.
Occupation numbers within the range [0,2] for spatial orbitals.
%}

% Unpack parameter set
param_RASCI = output_RASCI.meta.param;
% Unpack initial variables
norb        = param_RASCI.norb;
prefix      = param_PP.prefix;
stateI      = param_PP.stateI;
lcaofile    = param_PP.lcaofile;
flag_save   = param_PP.flag_save;
% Unpack output variables
string_ab   = output_RASCI.string_ab;
eigenvec    = output_RASCI.eigenvec;
set_info    = output_RASCI.set_info;
infostring  = output_RASCI.infostring;

% Error printout
if ~flag_save && length(stateI) > 1
  error('Variable overwrite risk! When flag_save is disabled, cannot define more than one initial state.')
end

% Load LCAO file of canonical orbitals
orb_lcao = importdata(string(lcaofile));
if size(orb_lcao,2) ~= sum(norb)
 error('Number of canonical orbitals in LCAO does not match number of RASCI spatial orbitals!')
end

disp('Generate natural orbitals')
% Iterate
for i = 1:length(stateI)
  disp('Calculate state 1-particle RDM of state ' + string(stateI(i)))
  evecI    = eigenvec(:, stateI(i));
  rdm1     = calc_rdm1(param_RASCI, string_ab, evecI, evecI, set_info);
  
  % Diagonalize state 1-RDM
  % Sort in descending occupation number
  [V, D] = eig(rdm1);
  [occ_num, ind] = sort(diag(D), 'descend');
  natorb = V(:,ind);
  disp('Natural orbital occupation numbers:')
  disp(transpose(occ_num))
  % Transform to AO basis
  natorb_lcao = orb_lcao*natorb;
  
  % Save
  if flag_save
    disp('Output natural orbitals as LCAO, and their corresponding occupation numbers in .dat files')
    savefile1 = string(prefix) + '_natorb_lcao_state' + string(stateI(i)) + string(infostring) + '.dat';
    writematrix(natorb_lcao, string(savefile1));
    savefile2 = string(prefix) + '_natorb_occnum_state' + string(stateI(i)) + string(infostring) + '.dat';
    writematrix(occ_num, string(savefile2));
  end
end
