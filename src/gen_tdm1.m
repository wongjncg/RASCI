function[tdm1_ao, tdm1_mo] = gen_tdm1(param_PP, output_RASCI)

%{
Calculate the spin-conserving transition 1-particle RDM between two states.
Obtain the transition density matrix in terms of either MO or AO basis.
Note: Due to matrix size, only the transition density matrix in MO basis can be saved in .dat file.
%}

% Unpack parameter set
param_RASCI = output_RASCI.meta.param;
% Unpack initial variables
norb        = param_RASCI.norb;
prefix      = param_PP.prefix;
stateI      = param_PP.stateI;
stateF      = param_PP.stateF;
lcaofile    = param_PP.lcaofile;
flag_save   = param_PP.flag_save;
% Unpack output variables
state_spin  = output_RASCI.state.spin;
string_ab   = output_RASCI.string_ab;
eigenvec    = output_RASCI.eigenvec;
set_info    = output_RASCI.set_info;
infostring  = output_RASCI.infostring;

% Error printout
if state_spin(stateI) ~= state_spin(stateF)
  error('Initial and final states have different spin multiplicities!')
end
if stateI == stateF
  error('Initial and final states are the same!')
end

% Load LCAO file of canonical orbitals
orb_lcao = importdata(lcaofile);
if size(orb_lcao,2) ~= sum(norb)
 error('Number of canonical orbitals in LCAO does not match number of RASCI spatial orbitals!')
end

disp('Generate spin-conserving transition density matrix')
disp('Calculate transition 1-particle RDM of initial state ' + string(stateI) + ' and final state ' + string(stateF))
disp('Spin multiplicity: ' + string(state_spin(stateI)))

evecI    = eigenvec(:, stateI);
evecF    = eigenvec(:, stateF);
tdm1_mo = calc_rdm1(param_RASCI, string_ab, evecI, evecF, set_info);
norm_tdm1 = sum(abs(tdm1_mo).^2, 'all');
disp('Frobenius norm (alpha + beta): ' + string(norm_tdm1))
% Basis transform transition density matrix from MO to AO basis
tdm1_ao = orb_lcao*tdm1_mo*transpose(orb_lcao);

% Save transition density matrix in MO basis
if flag_save
  disp('Output transition density matrix in .dat file')
  savefile = string(prefix) + '_tdm1_MO_state_i' + string(stateI) + '_f' + string(stateF) + string(infostring) + '.dat';
  writematrix(tdm1_mo, string(savefile));
end
