function[nH_out, nE_out] = update_nhole_nelec(param_RASCI, orb, type, nH_in, nE_in)

%{
Update nH & nE based on orbital subspace of a single creation/annihilation operator.
%}

% Unpack initial variables
norb = param_RASCI.norb;

if type == 'anni'
  if orb <= norb(1) % RAS1
    nH_out = nH_in + 1;
    nE_out = nE_in;
  elseif orb <= norb(1) + norb(2) % CAS
    nH_out = nH_in;
    nE_out = nE_in;
  else % RAS2
    nH_out = nH_in;
    nE_out = nE_in - 1;
  end
elseif type == 'crea'
  if orb <= norb(1) % RAS1
    nH_out = nH_in - 1;
    nE_out = nE_in;
  elseif orb <= norb(1) + norb(2) % CAS
    nH_out = nH_in;
    nE_out = nE_in;
  else % RAS2
    nH_out = nH_in;
    nE_out = nE_in + 1;
  end
end
