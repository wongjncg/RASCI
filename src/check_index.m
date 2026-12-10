function[out] = check_index(param_RASCI, string_ab, set_info)

%{
Check RASCI basis indexing.
Given a single basis of i-th index in basis set, run the give index function
to see if it gives the same i-th index.
%}

nbasis = size(string_ab,1);
out    = zeros(nbasis,3);

for i = 1:nbasis
  out(i,1) = i;
  out(i,2) = index_ras_binstring_ab(param_RASCI, string_ab(i,1:3), string_ab(i,4:6), set_info);
  % Set to 1 if index matches
  if out(i,1) == out(i,2)
    out(i,3) = 1;
  end
end

% Find and display number of mismatched indices.
nmatch = sum(out(:,3));
nerror = nbasis - nmatch;
disp('Number of mismatched indices = ' + string(nerror));
