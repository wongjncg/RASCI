function[val] = int_2e_antisym(e2,i,j,k,l)

%{
Obtain the antisymmetrized 2e-integral term <ij||kl>.
<ij||kl> = [ik|jl] - [il|jk], RHS in chemist notation.
%}

term1 = int_2e_real(e2,i,k,j,l);
term2 = int_2e_real(e2,i,l,j,k);
val = term1 - term2;
