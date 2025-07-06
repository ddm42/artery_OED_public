function [dataset_query,rows] = metadataToVDataset(metadata_T,dataset,metadata_T_query)
    %METADATATODISPDATASET Get Displacement MayoData from a table of metadata
    
    % Extract theoretical velocity associated with i_best
    [~, rows] = ismember(metadata_T_query{:,:}, metadata_T{:,:}, 'rows');

    % Get associated dataset
    dataset_query = dataset(:,:,rows);
end

