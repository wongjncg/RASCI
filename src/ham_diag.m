function[hdiag, debug_out] = ham_diag(param_RASCI, string_ab, e1, e2)

%{
Construct diagonal elements of Hamiltonian matrix from 1e and 2e integrals.

Equation:
H(i,i) = sum_i^{N_s} [i|i]_s + sum_i^{N_s'} [i|i]_s' + ...
         sum_{i>j}^{N_s} <ij||ij>_s + sum_{i>j}^{N_s'} <ij||ij>_s' + ...
	 sum_i^{N_s} sum_j^{N_s'} [ii|jj]_{s!=s'}
where
i, j     : indices of occupied orbitals
s, s'    : spin indices
N_s, N_s': number of occupied spin orbitals

Double counting of 2e integrals is eliminated (no 1/2 factor) by enforcing:
- For s = s', include only i > j.
- For s != s', only include alpha-beta spin block [ik|jl]
  where j,l \elem alpha & i,k \elem beta.
  Omit beta-alpha spin block [jl|ik].

IMPORTANT:
Definition of 1e integral [i|j]: i+_s, j_s
i: creation operator index
j: annihilation operator index
s: spin index
Definition of 2e integral in 2nd quantization: i+_s, j+_s', l_s', k_s
Notation: [ik|jl] (chemist) = <ij|kl> (physicist)
i, j : creation operator indices
k, l : annihilation operator indices
s, s': spin indices
Antisymmetrized 2e integral: <ij||kl> = [ik|jl] - [il|jk]
%}

% Unpack initial variables
norb       = param_RASCI.norb;
nelec_CAS  = param_RASCI.nelec_CAS;
flag_debug = param_RASCI.flag_debug;

% Initialize
dim       = size(string_ab,1); % Basis size
hdiag     = zeros(dim, 1, 'double');
debug_out = struct();

% Total alpha and beta electrons
na = norb(1) + nelec_CAS(1);
nb = norb(1) + nelec_CAS(2);

% Debug: Print orbital occupations
if flag_debug
  debug_out.occ_a = zeros(dim, na);
  debug_out.occ_b = zeros(dim, nb);
end

% Loop over basis
for iset = 1:dim
  % Occupied alpha/beta orbitals (set of operators)
  oa = anni1(param_RASCI, string_ab(iset,:), 'a');
  ob = anni1(param_RASCI, string_ab(iset,:), 'b');
  % Debug
  if flag_debug
    debug_out.occ_a(iset,:) = oa;
    debug_out.occ_b(iset,:) = ob;
  end
  % Sum 1e integral terms (alpha)
  for i = 1:na
    hdiag(iset) = hdiag(iset) + int_1e(e1, oa(i), oa(i));
    % Sum 2e integral terms (s != s') [ii|jj]
    for j = 1:nb
      hdiag(iset) = hdiag(iset) + int_2e_real(e2, oa(i), oa(i), ob(j), ob(j));
    end
  end
  % Sum 1e integral terms (beta)
  for i = 1:nb
    hdiag(iset) = hdiag(iset) + int_1e(e1, ob(i), ob(i));
  end

  % Sum 2e integral terms (s = s') <ij||ij>
  % Alpha
  for i = 2:na
    for j = 1:i-1
      hdiag(iset) = hdiag(iset) + int_2e_antisym(e2, oa(i), oa(j), oa(i), oa(j));
    end
  end
  % Beta
  for i = 2:nb
    for j = 1:i-1
      hdiag(iset) = hdiag(iset) + int_2e_antisym(e2, ob(i), ob(j), ob(i), ob(j));
    end
  end
end
