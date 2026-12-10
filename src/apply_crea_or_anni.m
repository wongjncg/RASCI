function[outstring] = apply_crea_or_anni(param_RASCI, string_ab, oper, oper_type, spin)

% Apply a single operator (creation/annihilation) onto RASCI binary strings for SINGLE SPIN

% Unpack initial variables
norb = param_RASCI.norb;

if spin == 'a' % Alpha
  outstring = string_ab(1:3);
elseif spin == 'b' % Beta
  outstring = string_ab(4:6);
end

% Annihilation (wrt. occupied orbital index)
if oper_type == 'anni'
  if oper <= norb(1) % RAS1
    outstring(1) = bitset(outstring(1), oper, 0);
  elseif oper <= norb(1) + norb(2) % CAS
    outstring(2) = bitset(outstring(2), oper-norb(1), 0);
  else % RAS2
    outstring(3) = bitset(outstring(3), oper-norb(1)-norb(2), 0);
  end

% Creation (wrt. empty orbital index)
elseif oper_type == 'crea'
  if oper <= norb(1) % RAS1
    outstring(1) = bitset(outstring(1), oper);
  elseif oper <= norb(1) + norb(2) % CAS
    outstring(2) = bitset(outstring(2), oper-norb(1));
  else % RAS2
    outstring(3) = bitset(outstring(3), oper-norb(1)-norb(2));
  end
end
