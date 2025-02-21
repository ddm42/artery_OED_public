logFile = 'progress_log.txt'; % Define log file

pid = feature('getpid');

% Write progress to log file (append mode)
fileID = fopen(logFile, 'a');
dateTimeString_local = char(datetime('now', 'Format', 'HH:mm:ss'));
fprintf(fileID, 'Completed: pid=%d, Time=%s\n', pid, dateTimeString_local);
fclose(fileID);