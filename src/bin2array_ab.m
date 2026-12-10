function[array] = bin2array_ab(param_RASCI, string_ab)

%{
Convert RASCI binary strings to 1D-array representing orbitals
string_ab info: [RAS1_a CAS_a RAS2_a RAS1_b CAS_b RAS2_b]
Orbital occupation info:
 2: Doubly-occupied
 1: Singly-occupied (alpha)
-1: Singly-occupied (beta)
 0: Empty
%}

% Unpack initial variables
norb = param_RASCI.norb;

% Convert
array_a = int8([bitget(string_ab(1), 1:norb(1)) ...
                bitget(string_ab(2), 1:norb(2)) ...
                bitget(string_ab(3), 1:norb(3))]);
array_b = int8([bitget(string_ab(4), 1:norb(1)) ...
                bitget(string_ab(5), 1:norb(2)) ...
                bitget(string_ab(6), 1:norb(3))]);
array = 3*array_a - array_b;
loc = array == 3;
array(loc) = 1;