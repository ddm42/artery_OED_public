% velocity_postprocessing.m
%
% velocity_postprocessing function - applies median filter within each
% image and butterworth lowpass filter in the slow-time direction
%   
%   input:  vm - estimated velocities
%               size(vm) = [a b c]
%                   a = depth samples
%                   b = image lines.
%                   c = slow time steps
%           DR - dynamic range (dB)
%           depths - vector of z-positions for each z dimension
%           image_line_locs - vector of x-positions of each image line
% 
function vm = velocity_postprocessing(vm,TemporalFilter,SpatialMedianFilter)
    % TemporalFilter = 0;
    % SpatialMedianFilter = 1;
    
    [NS,NL,Ne] = size(vm);
    if SpatialMedianFilter == 1 % depth and length of transducer
        for n1 = 1:Ne
            vm(:,:,n1) = medfilt2(vm(:,:,n1),[3 3]);
        end
    end
    
    if TemporalFilter == 1 % long time direction
        [bf,af] = butter(3,[50/(fprf/2) 950/(fprf/2)]);
        for n1 = 1:NS
            for n2 = 1:NL
                vm(n1,n2,:) = filtfilt(bf,af,vm(n1,n2,:));
            end
        end
    end
end