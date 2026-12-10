function[occ] = anni2_trunc(param_RASCI, string_ab, anni1, nH, nE, spin)

%{
From the occupied orbitals of SINGLE SPIN, generate set of allowed 2nd annihilation operator.
Prune based on nHE = nH + nE counts.
Initial binary strings within nHE <= Nord+2.
Final binary strings within nHE <= Nord+1.
Generate all indices that satisfy: occ > anni1. Disable by setting anni1 = 0.

Annihilation rules:
1) If nHE = Nord+2, must only annihilate in RAS2.
2) If nHE = Nord+1, cannot annihilate in RAS1.
%}

% Unpack initial variables
norb = param_RASCI.norb;
maxH = param_RASCI.maxH;
maxE = param_RASCI.maxE;
Nord = param_RASCI.Nord;

if spin == 'a' % Alpha
  string = string_ab(1:3);
elseif spin == 'b' % Beta
  string = string_ab(4:6);
end

% Initialize
occ = [];
nHE = nH + nE;
% Allow annihilation in RAS2 (decrease nHE by 1) for all cases
for i = 1:norb(3)
  if bitget(string(3), i) == 1 && i+norb(1)+norb(2) > anni1
    occ(end+1) = i + norb(1) + norb(2);
  end
end

% If nHE <= Nord+1, expand to include CAS
if nHE <= Nord+1
  for i = 1:norb(2)
    if bitget(string(2), i) == 1 && i + norb(1) > anni1
      occ(end+1) = i + norb(1);
    end
  end

  % If nHE <= Nord, expand to include RAS1 (increase nHE by 1)
  if nHE <= Nord
    for i = 1:norb(1)
      if bitget(string(1), i) == 1 && i > anni1
        occ(end+1) = i;
      end
    end
  end
end
