function[binstrings, counts] = ras_binstrings_1spin(param_RASCI, nelec)

%{
Generate all possible combinations of 3 binary strings representing [RAS1, CAS, RAS2] subspaces given [nH, delta, nE] for SINGLE SPIN.
Count the number of binary strings for the individual subspaces and total product.
Input:
- Number of [RAS1, CAS, RAS2] orbitals.
- Number of electrons in the 3 subspaces modified by [nH, delta, nE].
%}

% Unpack initial variables
norb = param_RASCI.norb;

% Binary strings for each subspace.
ras1 = gen_binstrings(norb(1), nelec(1));
cas  = gen_binstrings(norb(2), nelec(2));
ras2 = gen_binstrings(norb(3), nelec(3));
% Binary string counts
counts = [length(ras1), length(cas), length(ras2), length(ras1)*length(cas)*length(ras2)];

% Combine [RAS1, CAS, RAS2] binary strings.
% Subspace binary string nesting hierarchy: RAS1 > RAS2 > CAS
binstrings = zeros(counts(4), 3);
for i = 1:counts(1)     % RAS1
  for j = 1:counts(3)   % RAS2
    for k = 1:counts(2) % CAS
      binstrings( (i-1)*counts(3)*counts(2) + (j-1)*counts(2) + k, :) = [ras1(i) cas(k) ras2(j)];
    end
  end
end
