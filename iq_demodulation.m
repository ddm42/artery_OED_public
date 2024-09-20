% iq_demodulation.m
%
% iq_demodulation function - performs IQ demodulation on a set of images. 
% 
% This function was designed based on the explanation from Kirkhorn 1999.
%   
%   input:  imgs - set of RF images 
%               size(imgs) = [a N c]
%                   a = slow time steps
%                   N = depth samples
%                   c = image lines
%           M - hamming window order (for LPfilter)
%           fd - demodulation frequency (for 1D autocorrelation, must be
%                   equal to carrier frequency of US RF signal)
%           fs - sampling frequency of field-II
%   output: iqdata - iq form of images
% 
function [iqdata,k] = iq_demodulation(imgs,M,fd,fs)
    % 3.3 downmixing
    N = size(imgs,2);
    t = (0:N-1) / fs; % Time vector
    d = exp(-1i * 2 * pi * fd * t);
    IQ = imgs.*d;

    % 3.4 low-pass filtering
    fc = min(fd,fs/4); % cutoff frequency
    b = fir1(M,fc*2/fs);
    IQ = permute(IQ, [2, 1, 3]);
    IQ = filtfilt(b, 1, IQ);
    IQ = permute(IQ, [2, 1, 3]);

    % 3.5 decimation (downsampling)
    k = max(1,floor(fs/2/fc));
    iqdata = zeros([size(IQ,1) ceil(size(IQ,2)/k) size(IQ,3)]);
    for i = 1:size(IQ,1)
        iqdata(i,:,:) = downsample(IQ(i,:,:),k);
    end
end