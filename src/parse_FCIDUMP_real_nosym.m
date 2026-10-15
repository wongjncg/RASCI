function[core, h1e, h2e] = parse_FCIDUMP_real_nosym(inputfile, norb)

% Parse the core, 1e, and 2e integral terms from ORCA FCIDUMP file.
% Order of entries from first to last: 2e, 1e, core.
% Important conditions for using this function:
% - No orbital and wavefunction symmetry (make sure ISYM = 1, and ORBSYM all 1s).
% - Real orbitals (8-fold permutational symmetry in 2e integrals)
% If an integral is zero, FCIDUMP will not print out the value and corresponding indices.
% To ensure the code works properly, a complete set of indices is required even for zero value integrals.

fcidata = readmatrix(inputfile, 'NumHeaderLines', 4);

% Number of 1e and 2e integrals
n1e = norb*(norb+1)/2;
n2e = n1e*(n1e+1)/2;
% Parse terms in FCIDUMP
core = fcidata(fcidata(:,2)==0 & fcidata(:,4)==0, 1);
h1e_in = fcidata(fcidata(:,2)~=0 & fcidata(:,4)==0, 1:3);
h2e_in = fcidata(fcidata(:,2)~=0 & fcidata(:,4)~=0, :);

% Check for any missing indices in 1e integrals
if size(h1e_in,1) == n1e
  h1e = h1e_in;
else
  disp('Incomplete set of 1e integrals in FCIDUMP!');
  h1e = zeros(n1e,3);
  % Fill in indices
  for i = 1:norb
    for j = 1:norb
      ij = (i*(i-1)/2) + j;
      h1e(ij, 2) = i;
      h1e(ij, 3) = j;
    end
  end
  lag = 0; % Counter to track missing FCIDUMP 1e integral entries
  % Fill in 1e integral terms
  for n = 1:size(h1e,1)
    if all(h1e(n,2:3) == h1e_in(n-lag,2:3))
      h1e(n,1) = h1e_in(n-lag,1);
    else
      disp('Missing:');
      disp(h1e(,2:3));
      lag = lag + 1;
    end
  end
end

% Check for any missing indices in 2e integrals
if size(h2e_in,1) == n2e
  h2e = h2e_in;
else
  disp('Incomplete set of 2e integrals in FCIDUMP!');
  h2e = zeros(n2e,5);
  % Fill in indices
  for i = 1:norb
    for k = 1:i
      for j = 1:norb
        for l = 1:j
          ik = (i*(i-1)/2)+(k-1);
          sum_ik = ik*(ik+1)/2;
          jl = (j*(j-1)/2) + l;
          h2e(sum_ik + jl, 2) = i;
          h2e(sum_ik + jl, 3) = k;
          h2e(sum_ik + jl, 4) = j;
          h2e(sum_ik + jl, 5) = l;
        end
      end
    end
  end
  lag = 0; % Counter to track missing FCIDUMP 2e integral entries
  % Fill in 2e integral terms
  for n = 1:size(h2e,1)
    if all(h2e(n,2:5) == h2e_in(n-lag,2:5))
      h2e(n,1) = h2e_in(n-lag,1);
    else
      disp('Missing:');
      disp(h2e(,2:5));
      lag = lag + 1;
    end
  end
end
