function[empty] = crea2(param_RASCI, string_ab, crea1, nH, nE, spin)

%{
From the empty orbitals of SINGLE SPIN, generate set of allowed 2nd creation operator.
Prune based on nH and nE counts.
Initial binary strings within nH <= maxH+1 and nE <= maxE.
Final binary strings within nH <= maxH and nE <= maxE.
Generate all indices that satisfy: empty > crea1. Disable by setting crea1 = 0.

Creation rules:
1) If nH = maxH+1, must only create in RAS1.
2) If nE = maxE, cannot create in RAS2.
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
empty = [];
% Allow creation in RAS1 (decrease nH by 1) for all cases
for i = 1:norb(1)
  if bitget(string(1), i) == 0 && i > crea1
    empty(end+1) = i;
  end
end

% If nH <= maxH, expand to include CAS
if nH <= maxH
  for i = 1:norb(2)
    if bitget(string(2), i) == 0 && i+norb(1) > crea1
      empty(end+1) = i + norb(1);
    end
  end

  % If nE < maxE, expand to include RAS2 (increase nE by 1)
  if nE < maxE
    for i = 1:norb(3)
      if bitget(string(3), i) == 0 && i+norb(1)+norb(2) > crea1
        empty(end+1) = i + norb(1) + norb(2);
      end
    end
  end
end
