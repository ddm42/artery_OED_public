function [metadata_T,dataset] = MayoData_postprocessing(dataset,profiles,elasVal,viscVal,orgz_bool)
arguments
    dataset % Vdataset from Mayo Clinic data
    profiles
    elasVal
    viscVal
    orgz_bool = false % if you want to organize the data by vertPos
end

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

% Make size(dataset) = [Nx,Nt,M,Nz], last dimension stacks vertPos
if orgz_bool
    [Nx,Nt,~] = size(dataset);

    % sort table to get index order
    allNames = metadata_T.Properties.VariableNames;
    sortNames = setdiff(allNames, 'vertPos', 'stable');
    [metadata_T,ids] = sortrows(metadata_T, sortNames);
    dataset = dataset(:,:,ids);

    % sort dataset by vertPos last
    G = findgroups(metadata_T.vertPos);
    [~,ord] = sort(G);
    dataset = dataset(:,:,ord);
    metadata_T = metadata_T(ord,:);
    
    counts = accumarray(G,1);
    assert(all(counts == counts(1)));
    M = counts(1);
    dataset = reshape(dataset, Nx, Nt, M, numel(counts));

    % remove vertPos column and keep unique rows
    metadata_T = removevars(metadata_T,'vertPos');
    metadata_T = unique(metadata_T,'rows','stable');

end

end



