
%% ADDPATHS
paths = [ ...
    "absolute\path\1", ...      % git repo path
    "absolute\path\2" ...       % field II path
    ];

for i = 1:numel(paths)
    addpath(genpath(paths{i}))
end
