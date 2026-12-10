function[phase] = calc_phase(occ, crea, anni)

% Compute phase wrt. number of occupied orbitals in between creation-annihilation pair.

if crea > anni
  count = sum(occ > anni & occ < crea);
else
  count = sum(occ > crea & occ < anni);
end

phase = (-1)^count;
