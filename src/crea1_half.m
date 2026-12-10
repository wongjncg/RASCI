function[empty] = crea1_half(param_RASCI, string_ab, anni, spin)

%{
Find empty orbitals in a combination of RASCI binary strings for SINGLE SPIN.
Empty orbital indices in ascending order: RAS1 < CAS < RAS2.

If anni > 0, generate 'half' of the off-diagonal elements that satisfy: crea > anni.
If anni = 0, generate all the off-diagonal elements.
%}

% Unpack initial variables
norb = param_RASCI.norb;

if spin == 'a' % Alpha
  string = string_ab(1:3);
elseif spin == 'b' % Beta
  string = string_ab(4:6);
end

% Initialize
empty = [];
% RAS1
for i = 1:norb(1)
  if bitget(string(1), i) == 0 && i > anni
    empty(end+1) = i;
  end
end
% CAS
for i = 1:norb(2)
  if bitget(string(2), i) == 0 && i+norb(1) > anni
    empty(end+1) = i + norb(1);
  end
end
% RAS2
for i = 1:norb(3)
  if bitget(string(3), i) == 0 && i+norb(1)+norb(2) > anni
    empty(end+1) = i + norb(1) + norb(2);
  end
end
