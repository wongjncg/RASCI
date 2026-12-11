function[rdm1, rdm1_a, rdm1_b] = calc_rdm1(param_RASCI, string_ab, evecI, evecF, set_info)

%{
Calculate the 1-particle reduced density matrix (1-RDM) for spin-restricted case
including both spin contributions

Equation:
<psi_F|p+ q|psi_I>
where
psi_I : initial state
psi_F : final state
q (p+): annihilation (creation) operator
%}

% Unpack initial variables in structure array
norb           = param_RASCI.norb;
nelec_CAS      = param_RASCI.nelec_CAS;
maxH           = param_RASCI.maxH;
maxE           = param_RASCI.maxE;
flag_truncate  = param_RASCI.flag_truncate;
if flag_truncate
  Nord    = param_RASCI.Nord;
end
% Unpack initial set info (for initial nH & nE counts)
EH_1spin  = set_info.EH_1spin;
subtotal  = set_info.subtotal;

% Initialize
dim  = size(string_ab,1); % Basis size
rdm1_a = zeros(sum(norb), sum(norb));
rdm1_b = zeros(sum(norb), sum(norb));
   
nset = (maxH+1)*(maxE+1); % Set size (single spin)
% Counters to track (alpha, beta) spin pair sets of [nH, delta, nE]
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
  % Occupied orbitals
  oa = anni1(param_RASCI, string_ab(is,:), 'a');
  ob = anni1(param_RASCI, string_ab(is,:), 'b');

  % Alpha (anni.)
  for ia = 1:numel(oa)
    a1a = oa(ia);
    rdm1_a(a1a,a1a) = rdm1_a(a1a,a1a) + evecI(is)*evecF(is);
    [nH_a1, nE_a1] = update_nhole_nelec(param_RASCI, a1a, 'anni', nH_init, nE_init);
    ea = crea1_half(param_RASCI, string_ab(is,:), 0, 'a');

    % Alpha (crea.)
    for ja = 1:numel(ea)
      c1a = ea(ja);
      [nH_c1, nE_c1] = update_nhole_nelec(param_RASCI, c1a, 'crea', nH_a1, nE_a1);
      if (flag_truncate && nH_c1 + nE_c1 <= Nord) || ...
         (~flag_truncate && nH_c1 <= maxH && nE_c1 <= maxE)
        % Apply crea-anni pair and calculate phase
        swap_a = apply_crea_anni(param_RASCI, string_ab(is,:), c1a, a1a, 'a');
        phase_a = calc_phase(oa, c1a, a1a);
        out_ind = index_ras_binstring_ab(param_RASCI, swap_a, string_ab(is,4:6), set_info);
        rdm1_a(c1a,a1a) = rdm1_a(c1a,a1a) + phase_a*evecI(is)*evecF(out_ind);
      end
    end
  end

  % Beta (anni.)
  for ib = 1:numel(ob)
    a1b = ob(ib);
    rdm1_b(a1b,a1b) = rdm1_b(a1b,a1b) + evecI(is)*evecF(is);
    [nH_a1, nE_a1] = update_nhole_nelec(param_RASCI, a1b, 'anni', nH_init, nE_init);
    eb = crea1_half(param_RASCI, string_ab(is,:), 0, 'b');

    % Beta (crea.)
    for jb = 1:numel(eb)
      c1b = eb(jb);
      [nH_c1, nE_c1] = update_nhole_nelec(param_RASCI, c1b, 'crea', nH_a1, nE_a1);
      if (flag_truncate && nH_c1 + nE_c1 <= Nord) || ...
         (~flag_truncate && nH_c1 <= maxH && nE_c1 <= maxE)
        % Apply crea-anni pair and calculate phase
        swap_b = apply_crea_anni(param_RASCI, string_ab(is,:), c1b, a1b, 'b');
        phase_b = calc_phase(ob, c1b, a1b);
        out_ind = index_ras_binstring_ab(param_RASCI, string_ab(is,1:3), swap_b, set_info);
        rdm1_b(c1b,a1b) = rdm1_b(c1b,a1b) + phase_b*evecI(is)*evecF(out_ind);
      end
    end
  end
end

% Sum both spins (spin-traced 1-RDM)
rdm1 = rdm1_a + rdm1_b;
