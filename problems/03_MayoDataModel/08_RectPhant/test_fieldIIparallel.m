

parfor i = 1:2
  try
      % Simple Field II call
      field_init();
      fprintf('Thread %d: Field II initialized successfully\n', i);
  catch ME
      fprintf('Thread %d: Error - %s\n', i, ME.message);
  end
end