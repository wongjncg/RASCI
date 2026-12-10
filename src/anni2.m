function[occ] = anni2(param_RASCI, string_ab, anni1, nH, nE, spin)

%{
From the occupied orbitals of SINGLE SPIN, generate set of allowed 2nd annihilation operator.
Prune based on nH and nE counts.
Initial binary strings within nH <= maxH+1 and nE <= maxE+1.
Final binary strings within nH <= maxH+1 and nE <= maxE.
Generate all indices that satisfy: occ > anni1. Disable by setting anni1 = 0.

Annihilation rules:
1) If nE = maxE+1, must only annihilate in RAS2.
2) If nH = maxH+1, cannot annihilate in RAS1.
%}

% Unpack initial variables
norb = param_RASCI.norb;
maxH = param_RASCI.maxH;
maxE = param_RASCI.maxE;

if spin == 'a' % Alpha
  string = string_ab(1:3);
elseif spin == 'b' % Beta
  string = string_ab(4:6);
end

% Initialize
occ = [];
% Allow annihilation in RAS2 (decrease nE by 1) for all cases
for i = 1:norb(3)
  if bitget(string(3), i) == 1 && i+norb(1)+norb(2) > anni1
    occ(end+1) = i + norb(1) + norb(2);
  end
end

% If nE <= maxE, expand to include CAS
if nE <= maxE
  for i = 1:norb(2)
    if bitget(string(2), i) == 1 && i + norb(1) > anni1
      occ(end+1) = i + norb(1);
    end
  end

  % If nH <= maxH, expand to include RAS1 (increase nH by 1)
  if nH <= maxH
    for i = 1:norb(1)
      if bitget(string(1), i) == 1 && i > anni1
        occ(end+1) = i;
      end
    end
  end
end

