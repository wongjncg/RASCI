function[dyson] = calc_dyson(param_RASCI, delta, string_ab, evecI, evecF, set_infoI, set_infoF)

%{
Starting from an N electron state, apply a single creation (annihilation) operator to RASCI binary string
then find its index corresponding to the N+1 (N-1) electron basis. 

Calculate Dyson orbitals as:
- N to N+1: <psi_{N+1}|f_c+|psi_N>, f_c = sum_m c+_m MO_m
- N to N-1: <psi_{N-1}|f_a|psi_N> , f_a = sum_n a_n MO_n
where
psi   : state
N     : number of electrons in state
f     : field operator
n (m) : indices of occupied (unoccupied) orbitals
a (c+): annihilation (creation) operator
MO    : molecular orbitals

To keep nelec_a - nelec_b = 0 or 1 before and after electron addition (subtraction):
- If initial nelec_a > nelec_b, create in beta (annihilate in alpha).
- If initial nelec_a = nelec_b, create in alpha (annihilate in beta).
%}

% Unpack initial variables
norb          = param_RASCI.norb;
nelec_CAS     = param_RASCI.nelec_CAS;
maxH          = param_RASCI.maxH;
maxE          = param_RASCI.maxE;
flag_truncate = param_RASCI.flag_truncate;
if flag_truncate
  Nord    = param_RASCI.Nord;
end
% Unpack initial set info (for initial nH & nE counts)
EH_1spin  = set_infoI.EH_1spin;
subtotal  = set_infoI.subtotal;

% Initialize
dim = size(string_ab,1); % Basis size
dyson = zeros(sum(norb),1);

nset = (maxH+1)*(maxE+1); % Set size (single spin)
% Counters to track (alpha, beta) spin pair sets of [nH, delta, nE]
iset_a = 1;
iset_b = 0;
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
  % Occupied alpha/beta orbitals
  oa = anni1(param_RASCI, string_ab(is,:), 'a');
  ob = anni1(param_RASCI, string_ab(is,:), 'b');

  % N to N+1 (creation)
  if delta == 'add'
    % Empty alpha/beta orbitals
    ea = crea1_half(param_RASCI, string_ab(is,:), 0, 'a');
    eb = crea1_half(param_RASCI, string_ab(is,:), 0, 'b');

    % Case: Alpha creation operator
    if nelec_CAS(1) == nelec_CAS(2)
      for ia = 1:numel(ea)
        c1a = ea(ia);
        [nH_c1, nE_c1] = update_nhole_nelec(param_RASCI, c1a, 'crea', nH_init, nE_init);
        if (flag_truncate && nH_c1 + nE_c1 <= Nord) || ...
           (~flag_truncate && nH_c1 <= maxH && nE_c1 <= maxE)
          % Apply operator and calculate phase
          swap_a = apply_crea_or_anni(param_RASCI, string_ab(is,:), c1a, 'crea', 'a');
          count = sum(oa < c1a);
          phase = (-1)^count;
          % Find index in N+1 electron basis
          out_ind = index_ras_binstring_ab(param_RASCI, swap_a, string_ab(is,4:6), set_infoF);        
          dyson(c1a) = dyson(c1a) + phase*evecI(is)*evecF(out_ind);
        end
      end
    % Case: Beta creation operator
    elseif nelec_CAS(1) > nelec_CAS(2)
      for ib = 1:numel(eb)
        c1b = eb(ib);
        [nH_c1, nE_c1] = update_nhole_nelec(param_RASCI, c1b, 'crea', nH_init, nE_init);
        if (flag_truncate && nH_c1 + nE_c1 <= Nord) || ...
            (~flag_truncate && nH_c1 <= maxH && nE_c1 <= maxE)
          % Apply operator and calculate phase
          swap_b = apply_crea_or_anni(param_RASCI, string_ab(is,:), c1b, 'crea', 'b');
          count = sum(ob < c1b);
          phase = (-1)^count;
          % Find index in N+1 electron basis
          out_ind = index_ras_binstring_ab(param_RASCI, string_ab(is,1:3), swap_b, set_infoF);
          dyson(c1b) = dyson(c1b) + phase*evecI(is)*evecF(out_ind);
        end
      end
    end

  % N to N-1 (annihilation)
  elseif delta == 'sub'
    % Case: Alpha annihilation operator
    if nelec_CAS(1) > nelec_CAS(2)
      for ia = 1:numel(oa)
        a1a = oa(ia);
        [nH_a1, nE_a1] = update_nhole_nelec(param_RASCI, a1a, 'anni', nH_init, nE_init);
        if (flag_truncate && nH_a1 + nE_a1 <= Nord) || ...
           (~flag_truncate && nH_a1 <= maxH && nE_a1 <= maxE)
          % Apply operator and calculate phase
          swap_a = apply_crea_or_anni(param_RASCI, string_ab(is,:), a1a, 'anni', 'a');
          count = sum(oa < a1a);
          phase = (-1)^count;
          % Find index in N-1 electron basis
          out_ind = index_ras_binstring_ab(param_RASCI, swap_a, string_ab(is,4:6), set_infoF);
          dyson(a1a) = dyson(a1a) + phase*evecI(is)*evecF(out_ind);
        end
      end
    % Case: Beta annihilation operator
    elseif nelec_CAS(1) == nelec_CAS(2)
      for ib = 1:numel(ob)
        a1b = ob(ib);
        [nH_a1, nE_a1] = update_nhole_nelec(param_RASCI, a1b, 'anni', nH_init, nE_init);
        if (flag_truncate && nH_a1 + nE_a1 <= Nord) || ...
           (~flag_truncate && nH_a1 <= maxH && nE_a1 <= maxE)
          % Apply operator and calculate phase
          swap_b = apply_crea_or_anni(param_RASCI, string_ab(is,:), a1b, 'anni', 'b');
          count = sum(ob < a1b);
          phase = (-1)^count;
          % Find index in N-1 electron basis
          out_ind = index_ras_binstring_ab(param_RASCI, string_ab(is,1:3), swap_b, set_infoF);
          dyson(a1b) = dyson(a1b) + phase*evecI(is)*evecF(out_ind);
        end
      end
    end
  end
end
