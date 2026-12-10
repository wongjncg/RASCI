function[empty] = crea2_trunc(param_RASCI, string_ab, crea1, nH, nE, spin)

%{
From the empty orbitals of SINGLE SPIN, generate set of allowed 2nd creation operator.
Prune based on nHE = nH + nE counts.
Initial binary strings within nHE <= Nord+1.
Final binary strings within nHE <= Nord.
Generate all indices that satisfy: empty > crea1. Disable by setting crea1 = 0.

Creation rules:
1) If nHE = Nord+1, must only create in RAS1.
2) If nHE = Nord, cannot create in RAS2.
%}

% Unpack initial variables in structure array
norb = param_RASCI.norb;
maxH = param_RASCI.maxH;
maxE = param_RASCI.maxE;
Nord = param_RASCI.Nord;

if spin == 'a' % Alpha
  string = string_ab(1:3);
elseif spin == 'b' % Beta
  string = string_ab(4:6);
end

empty = [];
nHE = nH + nE;
% Allow creation in RAS1 (decrease nHE by 1) for all cases
for i = 1:norb(1)
  if bitget(string(1), i) == 0 && i > crea1
    empty(end+1) = i;
  end
end

% If nHE <= Nord, expand to include CAS
if nHE <= Nord
  for i = 1:norb(2)
    if bitget(string(2), i) == 0 && i+norb(1) > crea1
      empty(end+1) = i + norb(1);
    end
  end

  % If nHE <= Nord-1, expand to include RAS1 (increase nHE by 1)
  if nHE <= Nord - 1
    for i = 1:norb(3)
      if bitget(string(3), i) == 0 && i+norb(1)+norb(2) > crea1
        empty(end+1) = i + norb(1) + norb(2);
      end
    end
  end
end
