function[output2_RASCI] = rasci_add_sub_CASelec(param_RASCI, delta)

%{
Add/Subtract one electron from CAS orbitals for N+1 or N-1 electron system.
Then, run RASCI calculation.
Use for calculation of Dyson orbitals with respect to N electron system.
Electron count after addition/subtraction must satisfy: nelec_a - nelec_b = 0 or 1.

IMPORTANT: This function fails for the following cases:
- Zero orbital count in CAS.
- After addition/subtraction, CAS electron count negative or exceed 2x CAS orbital count.
%}

% Unpack initial variables
norb      = param_RASCI.norb;
nelec_CAS = param_RASCI.nelec_CAS;

% Empty CAS error
if norb(2) == 0
  error('Empty CAS! Must contain at least 1 orbital.')
end

% Update CAS electron count
if delta == 'add'
  if sum(nelec_CAS) == 2*norb(2)
    error('Full electron count in CAS. Cannot add electron!')
  end
  if nelec_CAS(1) == nelec_CAS(2)
    nelec_CAS(1) = nelec_CAS(1) + 1;
  elseif nelec_CAS(1) > nelec_CAS(2)
    nelec_CAS(2) = nelec_CAS(2) + 1;
  end
elseif delta == 'sub'
  if sum(nelec_CAS) == 0
    error('Empty electron count in CAS. Cannot remove electron!')
  end
  if nelec_CAS(1) == nelec_CAS(2)
    nelec_CAS(2) = nelec_CAS(2) - 1;
  elseif nelec_CAS(1) > nelec_CAS(2)
    nelec_CAS(1) = nelec_CAS(1) - 1;
  end
end

% Updatee parameters to run RASCI for N+1 or N-1 electron system.
param_RASCI.nelec_CAS(1) = nelec_CAS(1);
param_RASCI.nelec_CAS(2) = nelec_CAS(2);
% Perform RASCI for N-1 or N+1 electron system
output2_RASCI = rasci(param_RASCI);
