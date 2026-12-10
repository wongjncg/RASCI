function[val] = int_2e_real(e2,i,k,j,l)

%{
Given the 2e integral indices [ik|jl] in chemist notation, transform it to canonical form in FCIDUMP.
Account for 8-fold permutational symmetry of real orbitals.
Then, search the corresponding 2e integral term in FCIDUMP.

Canonical form criteria in FCIDUMP:
1) i >= k
2) j >= l
3) (i*(i-1)/2) + k >= (j*(j-1)/2) + l
%}

% Reorder indices
if i < k
  [i, k] = deal(k, i);
end
if j < l
  [j, l] = deal(l, j);
end
if (i*(i-1)/2) + k < (j*(j-1)/2) + l
  [i, k, j, l] = deal(j, l, i, k);
end

% Canonical form index position
ik = (i*(i-1)/2)+(k-1);
sum_ik = ik*(ik+1)/2;
jl = (j*(j-1)/2) + l;
ind = sum_ik + jl;

val = e2(ind,1);
