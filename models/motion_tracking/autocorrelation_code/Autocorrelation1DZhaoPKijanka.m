% Rewritten version of 'Autocorrelation1DZhao' function to speed up
% calculations. 
%
% NOTE: Works in a Matlab version of R2016a or newer!
%
% Rewritten by Piotr Kijanka:                              October 13, 2016
% _________________________________________________________________________

function v = Autocorrelation1DZhaoPKijanka(IQ,c,fprf,fdem,Twin,Zwin,MedFiltFlag)
% ATTENTION: fdem is NOT normalized by sampling frequency
% ATTENTION: if data was downsampled after IQ demod, divide fdem by
% k_downsample

[NS,NL,Ne] = size(IQ);          % NL = along the length of the transducer (x-direction)
erange = Twin;                  % Time window
srange = Zwin;                  % Depth (z axis) window
% auto1 = zeros(NS,Ne-1);       % Denominator of the 1D autocorrelation function
% auto2 = auto1;                % Numerator of the 1D autocorrelation function


v = zeros(NS-1,NL,Ne-1);        % Estimated velocity
NSVect = 1:NS-1;
NeVect = 1:Ne-1;

ConstantValueForV = c*fprf./(4*pi*fdem);

for n1 = 1:NL
    IQ1 = squeeze(IQ(:,n1,:));
    % Calculate the whole autocorrelation matrix prior to window selection
    I = real(IQ1);
    Q = imag(IQ1);
    auto1 = Q(:,1:end-1).*I(:,2:end)-I(:,1:end-1).*Q(:,2:end);
    auto2 = Q(:,1:end-1).*Q(:,2:end)+I(:,1:end-1).*I(:,2:end);    
    
    auto11 = movsum(movsum(auto1(NSVect,NeVect),[0,srange-1],1),[0,erange-1],2);
    auto21 = movsum(movsum(auto2(NSVect,NeVect),[0,srange-1],1),[0,erange-1],2);
    auto21(auto21==0) = NaN;
    
    vTemp = atan(auto11./auto21)*ConstantValueForV;
    vTemp(isnan(vTemp)) = 0;
    v(:,n1,:) = vTemp;
end

if MedFiltFlag == 1
%     for n = 1:Ne-erange+1
    for n = 1:Ne-1
        v(:,:,n) = medfilt2(v(:,:,n),[3 3]);
    end
end

disp('Autocorrelation procedure finished!')
