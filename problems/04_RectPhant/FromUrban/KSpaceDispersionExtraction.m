function [HFa1, HFa2, VFa1, VFa2, HFma, VFma, VF1m] = KSpaceDispersionExtraction(VF1,Threshold)

% size(VF1) = [Nk,Nf] ... the spectrum was transposed

% Masks
VF1M = flipud(abs(VF1))/max(abs(VF1(:)))>Threshold; % boolean matrix of spectrum magnitudes > Threshold
% [FF1,KF1] = meshgrid(fp,fliplr(kxp));
VF1m = flipud(abs(VF1)).*(flipud(abs(VF1))/max(abs(VF1(:)))>Threshold); % apply mask

% Horizontal
HFa1 = [];HFa2 = [];
HFma = ones(1,size(VF1M,1));
for n1 = 1:size(VF1M,1)
    [pks,locs] = findpeaks(VF1m(n1,:));
    if ~isempty(locs)
        HFa1 = [HFa1 n1*ones(1,length(locs))]; 
        HFa2 = [HFa2 locs]; 
        idx = find(pks==max(pks));
        HFma(n1) = locs(idx(1));
        clear locs
    end
end

% Vertical
VFa1 = [];VFa2 = [];
VFma = ones(1,size(VF1M,1));
for n1 = 1:size(VF1M,2)
    [pks,locs] = findpeaks(VF1m(:,n1)); 
    if ~isempty(locs)
        VFa1 = [VFa1 n1*ones(1,length(locs))]; % if f(1) has 2 peaks and f(2) has 3 peaks then HFa1 = [1 1 2 2 2]
        VFa2 = [VFa2 locs(:)']; % indices of the wavenumber associated with each peak in HFa1
        idx = find(pks==max(pks));
        VFma(n1) = locs(idx(1)); % 1st mode peak. indices of wavenumbers for each frequency
        clear locs
    end
end