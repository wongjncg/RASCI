function[outstring] = apply_crea_anni(param_RASCI, string_ab, crea, anni, spin)

%{
Apply creation-annihilation operator pair onto RASCI binary strings for SINGLET SPIN.
Use occupied/empty orbital index for annihilation/creation.
%}

% Unpack initial variables
norb = param_RASCI.norb;

if spin == 'a' % Alpha
  outstring = string_ab(1:3);
elseif spin == 'b' % Beta
  outstring = string_ab(4:6);
end

% Annihilation
if anni <= norb(1) % RAS1
  outstring(1) = bitset(outstring(1), anni, 0);
elseif anni <= norb(1) + norb(2) % CAS
  outstring(2) = bitset(outstring(2), anni-norb(1), 0);
else % RAS2
  outstring(3) = bitset(outstring(3), anni-norb(1)-norb(2), 0);
end

% Creation
if crea <= norb(1) % RAS1
  outstring(1) = bitset(outstring(1), crea);
elseif crea <= norb(1) + norb(2) % CAS
  outstring(2) = bitset(outstring(2), crea-norb(1));
else % RAS2
  outstring(3) = bitset(outstring(3), crea-norb(1)-norb(2));
end
