%% Template for running RASCI and postprocessing
% Code filepath
addpath('C:/Users/wong/Documents/GitHub/RASCI/src/');

%{
Here, we have the template for a RASCI calculation of a closed-shell system containing 8 electrons and 8 orbitals in the active space.
- 8 orbitals are partitioned into the 3 active subspaces as follow: 2 in RAS1, 4 in CAS, 2 in RAS2.
- Out of the 8 electrons, 4 are in RAS1. The remaining 4 in CAS: (2 alpha, 2 beta).
- Allow up to max 2 holes in RAS1, max 2 electrons in RAS2.
- Enable truncation scheme. Truncate the sum of RAS1 hole and RAS2 electron excitations up to 2.
- Save RASCI output as .mat file for future reference and postprocessing.
%}

%% RASCI
% Define input variables and parameters in structure array
param_RASCI.prefix        = 'template'; % String for output filename
param_RASCI.norb          = [2,4,2];    % [RAS1,CAS,RAS2]
param_RASCI.nelec_CAS     = [2,2];      % [alpha,beta]
param_RASCI.maxH          = 2;          % max number of holes in RAS1
param_RASCI.maxE          = 2;          % max number of electrons in RAS2
param_RASCI.nstate        = 10;         % number of lowest energy states to output
param_RASCI.Nord          = 2;          % nH+nE <= Nord truncation (only if flag_truncate = true)
param_RASCI.fcifile       = 'FCIDUMP';  % FCIDUMP filename
param_RASCI.flag_truncate = true;       % enable/disable truncation scheme
param_RASCI.flag_save     = true;       % enable/disable save of RASCI output as .mat file
param_RASCI.flag_sparse   = false;      % enable/disable array output of off-diagonal matrix elements
param_RASCI.flag_debug    = false;      % enable/disable debug Hamiltonian matrix

% Run RASCI
outputN   = rasci(param_RASCI);  % N electron system
% Run RASCI with addition/substraction of electron (for Dyson orbital calculation)
outputNp1 = rasci_add_sub_CASelec(param_RASCI, 'add'); % N+1 electron system
outputNm1 = rasci_add_sub_CASelec(param_RASCI, 'sub'); % N-1 electron system

%% Postprocessing
% Define input variables and parameters in structure array
% See '/gen_orbital_ORCA_molden/tools' for shell scripts to extract LCAO coefficients from MOLDEN
param_PP.prefix    = 'testrun';  % string for output filename
param_PP.stateI    = 1;          % state (initial)
param_PP.lcaofile  = 'LCAO.dat'; % file containing LCAO coefficients of canonical orbitals
param_PP.flag_save = true;       % save postprocessing output

% Generate Dyson orbitals from N electron initial state to set of N+1/N-1 electron final states
% Output variables in AO and MO basis
[dyson_p1_AO, dyson_p1_MO] = gen_dyson_LCAO(param_PP, 'add', outputN, outputNp1); % N to N+1
[dyson_m1_AO, dyson_m1_MO] = gen_dyson_LCAO(param_PP, 'sub', outputN, outputNm1); % N to N-1

% Generate natural orbitals of N electron initial state
[natorb_lcao, occ_num] = gen_natorb_LCAO(param_PP, outputN);

% Generate 1-particle transition density matrix between initial and final states
% Output variables in AO and MO basis
param_PP.stateF = 3; % final state (only for transition density matrix calculation)
[tdm1_AO, tdm1_MO] = gen_tdm1(param_PP, outputN);
