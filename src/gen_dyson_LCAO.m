function[dyson_lcao, dyson] = gen_dyson_LCAO(param_PP, delta, output_RASCI, output2_RASCI)

%{
Calculate Dyson orbitals between a single N electron state of choice
and the lowest few states for either an N-1 or N+1 electron system.
Output Dyson orbital probability amplitudes as LCAO.
%}

% Unpack parameter set
param_RASCI  = output_RASCI.meta.param;
param2_RASCI = output2_RASCI.meta.param;
% Unpack initial variables
norb         = param_RASCI.norb;
norb2        = param2_RASCI.norb;
prefix       = param_PP.prefix;
stateI       = param_PP.stateI;
lcaofile     = param_PP.lcaofile;
flag_save    = param_PP.flag_save;
% Initial state calculations (N electron system)
string_ab    = output_RASCI.string_ab;
eigenvecI    = output_RASCI.eigenvec;
set_infoI    = output_RASCI.set_info;
infostring   = output_RASCI.infostring;
% Final state calculations (N-1 or N+1 electron system)
eigenvecF    = output2_RASCI.eigenvec;
set_infoF    = output2_RASCI.set_info;

if ~flag_save && length(stateI) > 1
  error('Variable overwrite risk! When flag_save is disabled, cannot define more than one initial state.')
end
if all(norb ~= norb2)
  error('Number of spatial orbitals between initial and final states for all 3 subspaces must match!')
end

% Load LCAO file of canonical orbitals
orb_lcao   = importdata(lcaofile);
if size(orb_lcao,2) ~= sum(norb)
 error('Number of canonical orbitals in LCAO does not match number of RASCI spatial orbitals!')
end

% Initialize
nstate     = size(eigenvecF,2);
nAO        = size(orb_lcao,1);

disp('Generate Dyson orbitals')
% Iterate
for i = 1:length(stateI)
  dyson      = zeros(sum(norb), nstate);
  dyson_lcao = zeros(nAO, nstate);
  evecI      = eigenvecI(:, stateI(i));

  for j = 1:nstate
    evecF = eigenvecF(:,j);
    dyson(:,j) = calc_dyson(param_RASCI, delta, string_ab, evecI, evecF, set_infoI, set_infoF);
    % Print Dyson orbital info
    disp('Probability amplitudes:')
    if strcmp(delta, 'add')
      disp('N electron state ' + string(stateI(i)) + ' & N+1 electron state ' + string(j))
    elseif strcmp(delta, 'sub')
      disp('N electron state ' + string(stateI(i)) + ' & N-1 electron state ' + string(j))
    end
    disp(transpose(dyson(:,j)))
    disp('Norm = ' + string(sum(dyson(:,j).^2)))
    % Transform to AO basis
    dyson_lcao(:,j) = orb_lcao*dyson(:,j);
  end
  
  % Save
  if flag_save
    disp('Output Dyson orbital probability amplitudes as LCAO in .dat file')
    if strcmp(delta, 'add')
      savefile = string(prefix) + '_dyson_lcao_' + string(delta) + '_state' + string(stateI(i)) + string(infostring) + '.dat';
    elseif strcmp(delta, 'sub')
      savefile = string(prefix) + '_dyson_lcao_' + string(delta) + '_state' + string(stateI(i)) + string(infostring) + '.dat';
    end
    writematrix(dyson_lcao, string(savefile));
  end
end
