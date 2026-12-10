function[string_ab, set_info] = ras_binstrings_ab(param_RASCI)

%{
Generate full combinations of RASCI binary strings for (alpha, beta) spin pair.
Each combination contains 6 binary strings [a(RAS1, CAS, RAS2) b(RAS1, CAS, RAS2)] stored as unsigned 64-bit integers.
Given maxH & maxE, generate all possible [nH, delta, nE] values across both spins where:
- nH   : number of holes in RAS1
- delta: change of electron count in CAS (delta = nH - nE)
- nE   : number of electrons in RAS2

Store info of all (alpha, beta) spin pair sets in structure array including:
- EH_1spin  : [nH, delta, nE] values for SINGLE SPIN
- subtotal  : total number of combinations in each set
- counts_bin: number of binary strings in each subspace & spin for each set
              [ia ib counts_a(RAS1, CAS, RAS2) counts_b(RAS1, CAS, RAS2)]

IMPORTANT: Within a single spin & subspace, binary strings are in ascending order.
However, the entire RASCI binary strings are arranged in the following hierarchical order:
> Set spin nesting order: alpha > beta
>> RAS1 hole & RAS2 electron counts nesting order: nH > nE
>>> String spin nesting order: alpha > beta
>>>> Subspace nesting order: RAS1 > RAS2 > CAS
%}

% Unpack initial variables
norb      = param_RASCI.norb;
nelec_CAS = param_RASCI.nelec_CAS;
maxH      = param_RASCI.maxH;
maxE      = param_RASCI.maxE;
flag_truncate  = param_RASCI.flag_truncate;
if flag_truncate
  Nord    = param_RASCI.Nord;
end

% Generate sets of all possible [nH, delta, nE] values for SINGLE SPIN.
% Total number of electrons MUST be conserved (nE - nH = 0)!
n = (maxH+1)*(maxE+1);
EH_1spin = zeros(n,3);
for i = 0:maxH
  for j = 0:maxE
    EH_1spin( (i*(maxE+1)) + (j+1), :) = [i, i-j, j];
  end
end

% Binary string array: [a(RAS1, CAS, RAS2) b(RAS1, CAS, RAS2)]
string_ab  = uint64.empty;
% Number of combinations and binary strings in each set
subtotal   = zeros(n,n);
counts_bin = zeros(n*n, 8);

% Iterate across (alpha,beta) set
for ia = 1:n   % Alpha
  for ib = 1:n % Beta
    counts_bin( (ia-1)*n + ib, 1:2) = [ia ib];
    EH_ab = EH_1spin(ia,:) + EH_1spin(ib,:);
    % Skip for any of the following cases:
    % 1) If 'flag_truncate' is enabled, nH(a+b) + nE(a+b) > Nord
    % 2) Total RAS1 hole exceeds max.
    % 3) Total RAS2 electron exceeds max.
    % 4) RAS1 hole count exceeds RAS1 orbital count (either spin).
    % 5) RAS2 electron count exceeds RAS2 orbital count (either spin).
    % 6) CAS electron count exceeds CAS orbital count (either spin).
    % 7) CAS electron count negative (either spin).
    if (flag_truncate && EH_ab(1) + EH_ab(3) > Nord) || ...
       EH_ab(1) > maxH || ...
       EH_ab(3) > maxE || ...
       EH_1spin(ia,1) > norb(1) || EH_1spin(ib,1) > norb(1) || ...
       EH_1spin(ia,3) > norb(3) || EH_1spin(ib,3) > norb(3) || ...
       EH_1spin(ia,2) + nelec_CAS(1) > norb(2) || EH_1spin(ib,2) + nelec_CAS(2) > norb(2) || ...
       EH_1spin(ia,2) + nelec_CAS(1) < 0 || EH_1spin(ib,2) + nelec_CAS(2) < 0
      continue
    end
    % Alpha
    nelec_a = [norb(1)-EH_1spin(ia,1), nelec_CAS(1)+EH_1spin(ia,2), EH_1spin(ia,3)];
    [string_a, counts_a] = ras_binstrings_1spin(param_RASCI, nelec_a);
    % Beta
    nelec_b = [norb(1)-EH_1spin(ib,1), nelec_CAS(2)+EH_1spin(ib,2), EH_1spin(ib,3)];
    [string_b, counts_b] = ras_binstrings_1spin(param_RASCI, nelec_b);
    % Number of combinations and binary strings
    subtotal(ia,ib) = counts_a(4)*counts_b(4);
    counts_bin( (ia-1)*n + ib, 3:8) = [counts_a(1:3) counts_b(1:3)];
    % Combine binary strings into single array.
    for ja = 1:counts_a(4)   % Alpha
      for jb = 1:counts_b(4) % Beta
        string_ab = [string_ab; string_a(ja,:) string_b(jb,:)];
      end
    end

    % Collect set info into structure array
    set_info.EH_1spin   = EH_1spin;
    set_info.subtotal   = subtotal;
    set_info.counts_bin = counts_bin;
  end
end
