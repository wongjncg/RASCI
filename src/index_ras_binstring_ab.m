function[index] = index_ras_binstring_ab(param_RASCI, string_a, string_b, set_info)

%{
Given a single combination of RASCI binary strings for an (alpha, beta) spin pair,
determine if it is part of the basis.
Then, find the index within basis.

Hierarchical order of RASCI binary strings (see 'ras_binstrings_ab.m'):
> Set spin nesting order: alpha > beta
>> RAS1, RAS2 electron counts nesting order: nH > nE
>>> String spin nesting order: alpha > beta
>>>> Subspace nesting order: RAS1 > RAS2 > CAS
%}

% Unpack initial variables
norb     = param_RASCI.norb;
maxH     = param_RASCI.maxH;
maxE     = param_RASCI.maxE;
flag_truncate = param_RASCI.flag_truncate;
if flag_truncate
  Nord   = param_RASCI.Nord;
end
% Unpack set info
subtotal   = set_info.subtotal;
counts_bin = set_info.counts_bin;

index = 0;

% Count nH and nE for each spin
nH_a = sum( bitget(string_a(1), 1:norb(1)) == 0 );
nH_b = sum( bitget(string_b(1), 1:norb(1)) == 0 );
nE_a = sum( bitget(string_a(3), 1:norb(3)) );
nE_b = sum( bitget(string_b(3), 1:norb(3)) );

% Termination conditions
% Note: These messages are for checking efficient implementation of RASCI basis.
% Check maxH or maxE violations
if nH_a + nH_b > maxH
  disp("RAS1 hole count exceeded!")
  return
elseif nE_a + nE_b > maxE
  disp("RAS2 electron count exceeded!")
  return
end
% If 'flag_truncate' is enabled, check if total holes and electrons exceeds Nord
if flag_truncate
  ntotal = nH_a + nH_b + nE_a + nE_b;
  if ntotal > Nord
    disp("RAS1 hole + RAS2 electron count exceeded!")
    return
  end
end

% Identify [nH, delta, nE] set of (alpha,beta) spin pair
set_ia = nH_a*(maxE+1) + (nE_a+1);
set_ib = nH_b*(maxE+1) + (nE_b+1);
index_set = 0;
% Sum index up to the preceding set
subtotal_a = sum(subtotal,2);
for i = 1:set_ia-1
  index_set = index_set + subtotal_a(i);
end
for i = 1:set_ib-1
  index_set = index_set + subtotal(set_ia,i);
end

% Now account for binary string spin and subspace.
% Read counts_bin to determine number of combinations for each (alpha,beta) spin pair
% counts_bin info: [ia ib counts_a(RAS1, CAS, RAS2) counts_b(RAS1, CAS, RAS2)]
% Determine which row to read in counts_bin
n = (maxH+1)*(maxE+1);
iset = (set_ia-1)*n + set_ib;
% Alpha (Outer loop string spin index)
iRAS1_a = give_bin_index(string_a(1)) - 1;
iRAS2_a = give_bin_index(string_a(3)) - 1;
ialpha  = iRAS1_a*counts_bin(iset,5)*counts_bin(iset,4) + ...
          iRAS2_a*counts_bin(iset,4) + ...
          give_bin_index(string_a(2)) - 1;
% Beta (Inner loop string spin index)
iRAS1_b = give_bin_index(string_b(1)) - 1;
iRAS2_b = give_bin_index(string_b(3)) - 1;
ibeta   = iRAS1_b*counts_bin(iset,8)*counts_bin(iset,7) + ...
          iRAS2_b*counts_bin(iset,7) + ...
          give_bin_index(string_b(2));

% Get index
index = index_set + ialpha*counts_bin(iset,6)*counts_bin(iset,8)*counts_bin(iset,7) + ibeta;
