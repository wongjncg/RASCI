function[ham, debug_out] = ham_offdiag_half(param_RASCI, string_ab, set_info, e1, e2)

%{
Construct off-diagonal elements of Hamiltonian matrix from 1e and 2e integrals.
Use nH and nE counts to prune indices to sample for off-diagonal terms involving difference in 2 spin orbitals.
Construct only 'half' of the off-diagonal terms. Transpose to obtain the other 'half'.

Equations:
- For 1 spin orbital difference (no spin flip) such that
  |phi_2> = i+_s k_s |phi_1> where i != k:
  <phi_2|H|phi_1> = [i|k]_s + sum_{l!=k}^{N_s} <il||kl>_s + sum_l^{N_s'} [ik|ll]_{s!=s'}
- For 2 spin orbitals difference (no spin flip) such that
  |phi_2> = i+_s k_s j+_s' l_s' |phi_1> where i != k, j != l:
  If s = s', <phi_2|H|phi_1> = <ij||kl>_s where i != j, k != l.
  If s != s', <phi_2|H|phi_1> = [ik|jl]_{s!=s'}
where
i, j     : indices of unoccupied orbitals (for creation operators)
k, l     : indices of occupied orbitals (for annihilation operators)
s, s'    : spin indices
N_s, N_s': number of occupied spin orbitals

When using spin-restricted real orbitals, the Hamiltonian matrix is Hermitian: H(I,F) = H(F,I).
To improve computational efficiency, only one 'half' of the set is calculated by enforcing:
- For 1 spin orbital difference: i > k.
- For 2 spin orbitals difference, j > l. Then compute once:
-- If s != s', given the alpha-beta spin block H(I,F) = [ik|jl], then H(F,I) = [ki|lj]
   where j,l \elem alpha & i,k \elem beta.
   Omit beta-alpha spin block [jl|ik] to avoid double counting.
-- If s = s', evaluate H(I,F) = <ij||kl> where k > l & i > j.

RASCI binary strings are not in binary order (only individual active subspace binary strings).
Thus, this will not result in a strictly upper/lower triangular matrix.
To generate the full set of off-diagonal elements, do: H_full = H_half + tranpose(H_half).

IMPORTANT:
Definition of 1e integral [i|k]: i+_s, k_s
i: creation operator index
k: annihilation operator index
s: spin index
Definition of 2e integral in 2nd quantization [ik|jl]: i+_s, j+_s', l_s', k_s
Notation: [ik|jl] (chemist) = <ij|kl> (physicist)
i, j : creation operator indices
k, l : annihilation operator indices
s, s': spin indices
Antisymmetrized 2e integral: <ij||kl> = [ik|jl] - [il|jk]
%}

% Unpack initial variables
maxH     = param_RASCI.maxH;
maxE     = param_RASCI.maxE;
flag_truncate = param_RASCI.flag_truncate;
flag_debug    = param_RASCI.flag_debug;
flag_sparse   = param_RASCI.flag_sparse;
if flag_truncate
  Nord   = param_RASCI.Nord;
end
% Unpack set info
EH_1spin   = set_info.EH_1spin;
subtotal   = set_info.subtotal;

% Initialize
dim       = size(string_ab,1); % Basis size
dcount    = zeros(dim, dim, 'logical'); % Check double counting of 2 spin orbitals difference for s = s'
debug_out = struct();
% Check for sparse flag
if flag_sparse
  ham.pos = uint64.empty; % [i,j]
  ham.val = [];           % ham(i,j)
else
  ham = zeros(dim, dim, 'double'); % Matrix form
end

% Index array for debugging:
% spin1 array: [crea, anni, phase, spin]
% spin2 array: [crea_2, crea_1, anni_2, anni_1, phase, spin]
% NOTE: spin2 array stored in physicist notation <ij|kl>
% spin index: 1 (alpha), 2 (beta), 3 (alpha-beta)
% WARNING: Debug significantly slows down calculations with large basis size!
if flag_debug
  for ix = 1:dim
    for iy = 1:dim
      debug_out(ix,iy).spin1 = zeros(4,1); % 1 spin orbital difference.
      debug_out(ix,iy).spin2 = zeros(6,1); % 2 spin orbitals difference.    
    end
  end
end

nset = (maxH+1)*(maxE+1); % Set size (single spin)
% Counters to track (alpha, beta) spin pair sets of [nH, delta, nE].
iset_a    = 1;
iset_b    = 0;
set_count = 0; % Sum combinations across set

% Iterate
for is = 1:dim
  % Update set when sum exceeded
  % Set spin nesting order: alpha > beta
  if is > set_count
    while is > set_count
      if iset_b < nset
        iset_b = iset_b + 1;
      elseif iset_b == nset
        iset_a = iset_a + 1;
        iset_b = 1;
      end
      set_count = set_count + subtotal(iset_a,iset_b); % Update sum
    end
  end
  % Initial nH and nE
  nH_init = EH_1spin(iset_a,1) + EH_1spin(iset_b,1);
  nE_init = EH_1spin(iset_a,3) + EH_1spin(iset_b,3);
  % Occupied alpha/beta orbitals (1st set of anni. operators)
  oa = anni1(param_RASCI, string_ab(is,:), 'a');
  ob = anni1(param_RASCI, string_ab(is,:), 'b');

  % Alpha (1st anni.)
  for i = 1:numel(oa)
    a1a = oa(i);
    [nH_a1, nE_a1] = update_nhole_nelec(param_RASCI, a1a, 'anni', nH_init, nE_init);
    % Empty alpha orbitals (1st restricted set of crea. operators)
    ea = crea1_half(param_RASCI, string_ab(is,:), a1a, 'a');

    % Alpha (1st crea.): c1a > a1a
    for k = 1:numel(ea)
      c1a = ea(k);
      [nH_c1, nE_c1] = update_nhole_nelec(param_RASCI, c1a, 'crea', nH_a1, nE_a1);
      % 1st crea-anni pair (alpha)
      swap_a = apply_crea_anni(param_RASCI, string_ab(is,:), c1a, a1a, 'a');
      phase_a = calc_phase(oa, c1a, a1a);
      % nH & nE (or Nord) conditions:
      if (flag_truncate && nH_c1 + nE_c1 <= Nord) || ...
         (~flag_truncate && nH_c1 <= maxH && nE_c1 <= maxE)
        % Term: 1 spin orbital difference (alpha)
        out_ind = index_ras_binstring_ab(param_RASCI, swap_a, string_ab(is,4:6), set_info);
        if flag_debug
          debug_out(out_ind, is).spin1 = [c1a, a1a, phase_a, 1];
        end
        if out_ind == 0 % Outside basis
            disp('alpha')
            disp('Basis = ' + string(is))
            disp('Crea1 = ' + string(c1a))
            disp('Anni1 = ' + string(a1a))
            disp(string_ab(is,:))
            disp([swap_a string_ab(is,4:6)])
        else
          val = 0; % Initialize
          % Sum 1e integral term
          val = val + phase_a*int_1e(e1, c1a, a1a);
          % Sum 2e integral terms
          for j = 1:numel(ob) % s != s'
            val = val + phase_a*int_2e_real(e2, c1a, a1a, ob(j), ob(j));
          end
          for j = 1:numel(oa) % s = s'
            if oa(j) ~= a1a  % Exclude 1st anni. index
              val = val + phase_a*int_2e_antisym(e2, c1a, oa(j), a1a, oa(j));
            end
          end
          % Output
          if flag_sparse
            ham.pos = [ham.pos; out_ind is];
            ham.val = [ham.val; val];
          else
            ham(out_ind, is) = val;
          end
        end
      end

      % 2nd restricted set of beta anni. operators
      if flag_truncate
        o2b = anni2_trunc(param_RASCI, string_ab(is,:), 0, nH_c1, nE_c1, 'b');
      else
        o2b = anni2(param_RASCI, string_ab(is,:), 0, nH_c1, nE_c1, 'b');
      end

      % Beta (2nd anni.)
      for j = 1:numel(o2b)
        a2b = o2b(j);
        [nH_a2, nE_a2] = update_nhole_nelec(param_RASCI, a2b, 'anni', nH_c1, nE_c1);
        % 2nd restricted set of beta crea. operators
        if flag_truncate
          e2b = crea2_trunc(param_RASCI, string_ab(is,:), 0, nH_a2, nE_a2, 'b');
        else
          e2b = crea2(param_RASCI, string_ab(is,:), 0, nH_a2, nE_a2, 'b');
        end

        % Beta (2nd crea.)
        for l = 1:numel(e2b)
          c2b = e2b(l);
          % 2nd crea-anni pair (beta)
          swap_b = apply_crea_anni(param_RASCI, [swap_a string_ab(is,4:6)], c2b, a2b, 'b');
          phase_b = calc_phase(ob, c2b, a2b);
          % Term: 2 spin orbitals difference (alpha-beta)
          out_ind = index_ras_binstring_ab(param_RASCI, swap_a, swap_b, set_info);
          if flag_debug
            debug_out(out_ind, is).spin2 = [c2b, c1a, a2b, a1a, phase_a*phase_b, 3];
          end
          if out_ind == 0 % Outside basis
            disp('alpha-beta')
            disp('Basis = ' + string(is))
            disp('Crea1 = ' + string(c1a))
            disp('Anni1 = ' + string(a1a))
            disp('Crea2 = ' + string(c2b))
            disp('Anni2 = ' + string(a2b))
            disp(string_ab(is,:))
            disp([swap_a string_ab(is,4:6)])
            disp([swap_a swap_b])
          else
            val = phase_a*phase_b*int_2e_real(e2, c2b, a2b, c1a, a1a);
            if flag_sparse
              ham.pos = [ham.pos; out_ind is];
              ham.val = [ham.val; val];
            else
              ham(out_ind, is) = val;
            end
          end
        end
      end

      % Orbital occupation after 1st crea-anni pair (for 2nd phase calc.)
      oa_aft = anni1(param_RASCI, [swap_a string_ab(is,4:6)], 'a');
      % 2nd restricted set of alpha anni. operators
      if flag_truncate
        o2a = anni2_trunc(param_RASCI, string_ab(is,:), a1a, nH_c1, nE_c1, 'a');
      else
        o2a = anni2(param_RASCI, string_ab(is,:), a1a, nH_c1, nE_c1, 'a');
      end
      % Exclude orbital in 1st anni. from set
      o2a(o2a == a1a) = [];

      % Alpha (2nd anni.)
      for j = 1:numel(o2a)
        a2a = o2a(j);
        [nH_a2, nE_a2] = update_nhole_nelec(param_RASCI, a2a, 'anni', nH_c1, nE_c1);
        % 2nd restricted set of alpha crea. operators
        if flag_truncate
          e2a = crea2_trunc(param_RASCI, string_ab(is,:), c1a, nH_a2, nE_a2, 'a');
        else
          e2a = crea2(param_RASCI, string_ab(is,:), c1a, nH_a2, nE_a2, 'a');
        end
        % Exclude orbital in 1st crea. from set
        e2a(e2a == c1a) = [];

        % Alpha (2nd crea.)
        for l = 1:numel(e2a)
          c2a = e2a(l);
          % 2nd crea-anni pair (alpha)
          swap_a2 = apply_crea_anni(param_RASCI, [swap_a string_ab(is,4:6)], c2a, a2a, 'a');
          phase_a2 = calc_phase(oa_aft, c2a, a2a);
          % Term: 2 spin orbitals difference (alpha-alpha)
          out_ind = index_ras_binstring_ab(param_RASCI, swap_a2, string_ab(is,4:6), set_info);
          if flag_debug
            debug_out(out_ind, is).spin2 = [c2a, c1a, a2a, a1a, phase_a*phase_a2, 1];
          end
          if out_ind == 0 % Outside basis
            disp('alpha2')
            disp('Basis = ' + string(is))
            disp('Crea1 = ' + string(c1a))
            disp('Anni1 = ' + string(a1a))
            disp('Crea2 = ' + string(c2a))
            disp('Anni2 = ' + string(a2a))
            disp(string_ab(is,:))
            disp([swap_a string_ab(is,4:6)])
            disp([swap_a2 string_ab(is,4:6)])
          else
            % 2e integral term
            val = phase_a*phase_a2*int_2e_antisym(e2, c2a, c1a, a2a, a1a);
            if flag_sparse
              ham.pos = [ham.pos; out_ind is];
              ham.val = [ham.val; val];
            else
              ham(out_ind, is) = val;
            end
          end
        end
      end
    end
  end

  % Beta (1st anni.)
  for i = 1:numel(ob)
    a1b = ob(i);
    [nH_a1, nE_a1] = update_nhole_nelec(param_RASCI, a1b, 'anni', nH_init, nE_init);
    % Empty beta orbitals (1st restricted set of crea. operators)
    eb = crea1_half(param_RASCI, string_ab(is,:), a1b, 'b');    

    % Beta (1st anni.): c1b > a1b
    for k = 1:numel(eb)
      c1b = eb(k);
      [nH_c1, nE_c1] = update_nhole_nelec(param_RASCI, c1b, 'crea', nH_a1, nE_a1);
      % 1st crea-anni pair (beta)
      swap_b = apply_crea_anni(param_RASCI, string_ab(is,:), c1b, a1b, 'b');
      phase_b = calc_phase(ob, c1b, a1b);
      % nH & nE (or Nord) conditions:
      if (flag_truncate && nH_c1 + nE_c1 <= Nord) || ...
         (~flag_truncate && nH_c1 <= maxH && nE_c1 <= maxE)
        % Term: 1 spin orbital difference (beta)
        out_ind = index_ras_binstring_ab(param_RASCI, string_ab(is,1:3), swap_b, set_info);
        if flag_debug
          debug_out(out_ind, is).spin1 = [c1b, a1b, phase_b, 2];
        end
        if out_ind == 0 % Outside basis
          disp('beta')
          disp('Basis = ' + string(is))
          disp('Crea1 = ' + string(c1b))
          disp('Anni1 = ' + string(a1b))
          disp(string_ab(is,:))
          disp([string_ab(is,1:3), swap_b])
        else
          val = 0; % Initialize
          % Sum 1e integral term
          val = val + phase_b*int_1e(e1, c1b, a1b);
          % Sum 2e integral terms
          for j = 1:numel(oa) % s != s'
            val = val + phase_b*int_2e_real(e2, c1b, a1b, oa(j), oa(j));
          end
          for j = 1:numel(ob) % s = s'
            if ob(j) ~= a1b % Exclude 1st anni. index
              val = val + phase_b*int_2e_antisym(e2, c1b, ob(j), a1b, ob(j));
            end
          end
          if flag_sparse
            ham.pos = [ham.pos; out_ind is];
            ham.val = [ham.val; val];
          else
            ham(out_ind, is) = val;
          end
        end
      end

      % Orbital occupation after 1st crea-anni pair (for 2nd phase calc.)
      ob_aft = anni1(param_RASCI, [string_ab(is,1:3) swap_b], 'b');
      % 2nd restricted set of beta anni. operators
      if flag_truncate
        o2b = anni2_trunc(param_RASCI, string_ab(is,:), a1b, nH_c1, nE_c1, 'b');
      else
        o2b = anni2(param_RASCI, string_ab(is,:), a1b, nH_c1, nE_c1, 'b');
      end
      % Exclude orbital in 1st crea. from set
      o2b(o2b == a1b) = [];

      % Beta (2nd anni.)
      for j = 1:numel(o2b)
        a2b = o2b(j);
        [nH_a2, nE_a2] = update_nhole_nelec(param_RASCI, a2b, 'anni', nH_c1, nE_c1);
        % 2nd restricted set of beta crea. operators
        if flag_truncate
          e2b = crea2_trunc(param_RASCI, string_ab(is,:), c1b, nH_a2, nE_a2, 'b');
        else
          e2b = crea2(param_RASCI, string_ab(is,:), c1b, nH_a2, nE_a2, 'b');
        end
        % Exclude orbital in 1st crea. from set
        e2b(e2b == c1b) = [];

        % Beta (2nd crea.)
        for l = 1:numel(e2b)
          c2b = e2b(l);
          % 2nd crea-anni pair (beta)
          swap_b2 = apply_crea_anni(param_RASCI, [string_ab(is,1:3) swap_b], c2b, a2b, 'b');
          phase_b2 = calc_phase(ob_aft, c2b, a2b);
          % Term: 2 spin orbitals difference (beta-beta)
          out_ind = index_ras_binstring_ab(param_RASCI, string_ab(is,1:3), swap_b2, set_info);
          if flag_debug
            debug_out(out_ind, is).spin2 = [c2b, c1b, a2b, a1b, phase_b*phase_b2, 2];
          end
          if out_ind == 0 % Outside basis
            disp('beta2')
            disp('Basis = ' + string(is))
            disp('Crea1 = ' + string(c1b))
            disp('Anni1 = ' + string(a1b))
            disp('Crea2 = ' + string(c2b))
            disp('Anni2 = ' + string(a2b))
            disp(string_ab(is,:))
            disp([string_ab(is,1:3) swap_b])
            disp([string_ab(is,1:3) swap_b2])
          else
            % 2e integral term
            val = phase_b*phase_b2*int_2e_antisym(e2, c2b, c1b, a2b, a1b);
            if flag_sparse
              ham.pos = [ham.pos; out_ind is];
              ham.val = [ham.val; val];
            else
              ham(out_ind, is) = val;
            end
          end
        end
      end
    end
  end
end
