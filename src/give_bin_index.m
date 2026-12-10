function[index] = give_bin_index(binstring)

%{
Take binary string then output its index within binary string set containing the same number of 1s.
Index in ascending numeric value of binary strings.
%}

% Find digits containing 1s
pos = find( bitget(binstring, 1:64) ) - 1; % 64-bit limit

index = 1;
for n = 1:numel(pos)
  if pos(n) >= n
    index = index + nchoosek(pos(n), n);
  end
end
