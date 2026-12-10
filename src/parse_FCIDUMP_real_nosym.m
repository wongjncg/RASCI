function[core, e1, e2] = parse_FCIDUMP_real_nosym(filename, norb)

%{
Parse the core, 1e, and 2e integral terms from ORCA FCIDUMP file.
Order of entries from first to last: 2e, 1e, core.
Important conditions for using this function:
- No orbital and wavefunction symmetry (make sure ISYM = 1, and all 1s in ORBSYM).
- Real orbitals (8-fold permutational symmetry in 2e integrals)
If an integral is zero, FCIDUMP will not print out the value and corresponding indices.
To ensure the code works properly, a complete set of indices is required even for zero value integrals.
%}

fcidata = readmatrix(filename, 'NumHeaderLines', 4);

% Number of 1e and 2e integrals
n1e = norb*(norb+1)/2;
n2e = n1e*(n1e+1)/2;
% Parse
core  = fcidata(fcidata(:,2)==0 & fcidata(:,4)==0, 1);
e1_in = fcidata(fcidata(:,2)~=0 & fcidata(:,4)==0, 1:3);
e2_in = fcidata(fcidata(:,2)~=0 & fcidata(:,4)~=0, :);

% Check for any missing indices in 1e integrals
if size(e1_in,1) == n1e
  e1 = e1_in;
else
  disp('Incomplete set of 1e integrals in FCIDUMP!');
  e1 = zeros(n1e,3);
  % Fill in indices
  for i = 1:norb
    for j = 1:norb
      ij = (i*(i-1)/2) + j;
      e1(ij, 2) = i;
      e1(ij, 3) = j;
    end
  end
  lag = 0; % Counter for missing FCIDUMP 1e integral entries
  % Fill in 1e integral terms
  for i = 1:size(e1,1)
    if all(e1(i,2:3) == e1_in(i-lag,2:3))
      e1(i,1) = e1_in(i-lag,1);
    else
      disp('Missing:');
      disp(e1(i,2:3));
      lag = lag + 1;
    end
  end
end

% Check for any missing indices in 2e integrals
if size(e2_in,1) == n2e
  e2 = e2_in;
else
  disp('Incomplete set of 2e integrals in FCIDUMP!');
  e2 = zeros(n2e,5);
  % Fill in indices
  for i = 1:norb
    for k = 1:i
      for j = 1:norb
        for l = 1:j
          ik = (i*(i-1)/2)+(k-1);
          sum_ik = ik*(ik+1)/2;
          jl = (j*(j-1)/2) + l;
          e2(sum_ik + jl, 2) = i;
          e2(sum_ik + jl, 3) = k;
          e2(sum_ik + jl, 4) = j;
          e2(sum_ik + jl, 5) = l;
        end
      end
    end
  end
  lag = 0; % Counter for missing FCIDUMP 2e integral entries
  % Fill in 2e integral terms
  for i = 1:size(e2,1)
    if all(e2(i,2:5) == e2_in(i-lag,2:5))
      e2(i,1) = e2_in(i-lag,1);
    else
      disp('Missing:');
      disp(e2(i,2:5));
      lag = lag + 1;
    end
  end
end
