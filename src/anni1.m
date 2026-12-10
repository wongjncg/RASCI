function[occ] = anni1(param_RASCI, string_ab, spin)

%{
Find electron occupations in a combination of RASCI binary strings for SINGLE SPIN.
Occupation indices in ascending orbital order: RAS1 < CAS < RAS2.
%}

% Unpack initial variables
norb = param_RASCI.norb;

% Spin
if spin == 'a' % Alpha
  string = string_ab(1:3);
elseif spin == 'b' % Beta
  string = string_ab(4:6);
end

% Initialize
occ = [];
% RAS1
for i = 1:norb(1)
  if bitget(string(1), i) == 1
    occ(end+1) = i;
  end
end
% CAS
for i = 1:norb(2)
  if bitget(string(2), i) == 1
    occ(end+1) = i + norb(1);
  end
end
% RAS2
for i = 1:norb(3)
  if bitget(string(3), i) == 1
    occ(end+1) = i + norb(1) + norb(2);
  end
end
