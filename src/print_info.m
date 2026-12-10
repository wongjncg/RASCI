function print_info(param_RASCI)

% Print information of RASCI calculation.

% Unpack initial variables
prefix    = param_RASCI.prefix;
norb      = param_RASCI.norb;          
nelec_CAS = param_RASCI.nelec_CAS;
maxH      = param_RASCI.maxH;
maxE      = param_RASCI.maxE;
nstate    = param_RASCI.nstate;
flag_truncate = param_RASCI.flag_truncate;
flag_save     = param_RASCI.flag_save;
flag_sparse   = param_RASCI.flag_sparse;
flag_debug    = param_RASCI.flag_debug;
if flag_truncate
  Nord    = param_RASCI.Nord;
end

disp(newline)
disp('--------------------')
disp('MATLAB RASCI code by JIAN CHENG WONG')
disp('----------')
disp('File prefix: ' + string(prefix))
disp('----------')
disp('RASCI calculation: ' + string(sum(norb)) + ' orbitals, ' + string(2*norb(1)+sum(nelec_CAS)) + ' electrons.')
disp('RAS1/CAS/RAS2 subspaces size: ' + string(norb(1)) + '/' + string(norb(2)) + '/' + string(norb(3)) + ' orbitals.')
disp('Total alpha/beta electrons: ' + string(norb(1)+nelec_CAS(1)) + '/' + string(norb(1)+nelec_CAS(2)) + ' electrons.')
disp('Initial CAS alpha/beta electrons: ' + string(nelec_CAS(1)) + '/' + string(nelec_CAS(2)) + ' electrons.')
disp('----------')
disp('max RAS1 hole     = ' + string(maxH))
disp('max RAS2 electron = ' + string(maxE))
disp('----------')
disp('Number of eigenstates to compute = ' + string(nstate))
disp('----------')

if flag_truncate
  disp('Truncate to order ' + string(Nord) + ' of max RAS1 hole + max RAS2 electron.')
else
  disp('Generate all combinations within max RAS1 hole & RAS2 electron')
end
disp('----------')

if flag_sparse
  disp('Print only non-zero off-diagonal terms as vectors.')
else
  disp('Output off-diagonal terms as part of Hamiltonian matrix.')
end

if flag_save
  disp('Save output.')
end

if flag_debug
  disp('Debug mode. CAUTION: Code will run slower!')
end
disp('--------------------')
disp(newline)
