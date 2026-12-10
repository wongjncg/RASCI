function[params] = read_input(filename)

%{
Read input file containing initial RASCI variables.
Store variables in structure array.
%}

if ~isfile(filename)
  error('File not found: %s', filename);
end

params = struct();

% Read input file lines
lines       = readlines(filename);
nline       = length(lines);

for i = 1:nline
  % Skip lines without '='
  if ~contains(lines(i), '=')
    continue
  end

  % Check for comment. Skip if 1st instance of '=' is part of comment
  pos_eq  = regexp(lines(i), '=');
  pos_com = regexp(lines(i), '[!%#]');
  if pos_eq(1) > pos_com(1)
    continue
  end

  % Extract variable line by line
  name = strip(extractBefore(lines(i), '='));
  if contains(name, 'prefix') || contains(name, 'file') % String variable
    pos_text = regexp(lines(i), '[''"]');
    if isempty(pos_textmarker)
      if isempty(pos_com)
        value = strip(extractAfter(lines(i), '='));
      else
        value = strip(extractBetween(lines(i), '=', pos_com(1)-1));
      end
    else
      value = strip(extractBetween(lines(i), pos_text(1)+1, pos_text(2)-1));
    end
    params.(name) = value;
  else % Number, logical variables (inc. arrays)
    if isempty(pos_com)
      value = strip(extractAfter(lines(i), '='));
    else
      value = strip(extractBetween(lines(i), '=', pos_com(1)-1));
    end
    params.(name) = str2num(value);
  end
end
