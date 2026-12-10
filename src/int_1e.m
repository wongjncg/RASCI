function[val] = int_1e(e1,i,j)

%{
Search 1e integral term [i|j] parsed from FCIDUMP.
Account for symmetry [i|j] = [j|i].
%}

if i >= j
  ind = (i*(i-1)/2) + j;
else
  ind = (j*(j-1)/2) + i;
end

val = e1(ind,1);
