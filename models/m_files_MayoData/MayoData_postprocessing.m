function [metadata_T,dataset] = MayoData_postprocessing(dataset,profiles,elasVal,viscVal)

% permute the dataset dimensions
dataset = permute(dataset,[2 3 1]); % [Ns Nx Nt] --> [Nx Nt Ns]

% Convert character array to cell array of strings
profilesCell = cellstr(profiles);

% Extract F/N, verticalPos, noiseLevel, mu_1, mu_2
pattern = '(\d+)waveMean(\d+)N(\d+)';
tokens = regexp(profilesCell, pattern, 'tokens');

% Initialize vectors
numProfiles = numel(tokens);
fnum = zeros(numProfiles, 1); % F/N
vertPos = zeros(numProfiles, 1); % vertical position where data was extracted (read paper)
nslvl = zeros(numProfiles, 1); % noise level

% Populate vectors
for i = 1:numProfiles
    fnum(i) = str2double(tokens{i}{1}{1});
    vertPos(i) = str2double(tokens{i}{1}{2});
    nslvl(i) = str2double(tokens{i}{1}{3});
end
elasVal = reshape(elasVal,[],1);
viscVal = reshape(viscVal,[],1);

% Create metadata table: elasVal, viscVal, fnum, vertPos, nslvl
metadata_T = table(elasVal,viscVal,fnum,vertPos,nslvl);

end