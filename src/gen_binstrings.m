function[binstrings] = gen_binstrings(norb, nelec)

%{
Given the number of orbitals and electrons, generate all possible occupations as binary strings in ascending order.
Store as array of 64-bit unsigned integers.
When converted from decimal to binary, orbitals are represented by digit positions where:
1 for occupied, 0 for empty (Note: Leading zeros not shown!)
%}

% Errors
if norb > 64
  error('Number of orbitals exceed 64-bit limit!')
end
if nelec > norb
  error('Number of electrons exceed number of orbitals!')
end

count = uint64(1);
for i = 1:nelec
  count = count*(norb - nelec + i)/i;
end

R = norb - nelec;
b = ones(1, R+1);
prev = zeros(1, count, 'uint64');
curr = zeros(1, count, 'uint64');

for k = 1:nelec
  pos = 0;
  for j = 0:R
    L = b(j+1);
    bit = bitshift(uint64(1), k-1+j);
    curr(pos+1:pos+L) = prev(1:L) + bit;
    pos = pos + L;
  end
  [prev, curr] = deal(curr, prev);
  b = cumsum(b);
end

binstrings = prev;
