function v = Autocorrelation2D_ddm(IQ,c,fprf,fdem,fs_zHz,Twin,Zwin,MedFiltFlag)
% ATTENTION: fdem is NOT normalized by sampling frequency
% ATTENTION: if data was downsampled after IQ demod, divide fdem by
% k_downsample

% inputs: 
%       IQ = IQ data
%       c = speed of sound
%       fprf = SLOW-time sample frequency
%       fdem = demodulation frequency
%       Twin = slow-time window of constant velocity for autocorrelation
%       Zwin = depth window of constant velocity
%       MedFiltFlag = 3x3 window median filter layer for each slow-time step.

[NS,NL,Ne] = size(IQ);          % NL = along the length of the transducer (x-direction)
erange = Twin;                   % Time window - long time
srange = Zwin;                   % Depth (z axis) window - short time
% auto1 = zeros(NS,Ne-1);       % Denominator of the 1D autocorrelation function
% auto2 = auto1;                % Numerator of the 1D autocorrelation function
v = zeros(NS-srange+1,NL,Ne-erange);   % Estimated velocity
phi1 = zeros(NS-srange+1,NL,Ne-erange);
phi2 = zeros(NS-srange+1,NL,Ne-erange);

for n1 = 1:NL % NL is along the length of the transducer
    IQ1 = squeeze(IQ(:,n1,:));
    % Calculate the whole autocorrelation matrix prior to window selection
    I = real(IQ1);
    Q = imag(IQ1);
    auto1 = Q(:,1:end-1).*I(:,2:end)-I(:,1:end-1).*Q(:,2:end); % element multiplication
    auto2 = Q(:,1:end-1).*Q(:,2:end)+I(:,1:end-1).*I(:,2:end);
    for n2 = 1:NS-srange
        for n3 = 1:Ne-erange
            % Select the specific block where 2D autocorrelation is performed
            auto11 = sum(sum(auto1(n2:n2+srange-1,n3:n3+erange-1)));
            auto21 = sum(sum(auto2(n2:n2+srange-1,n3:n3+erange-1)));
            if auto21 == 0
                phi1(n2,n1,n3) = 0;
            else
                phi1(n2,n1,n3) = atan(auto11/auto21);
            end
        end
    end


    auto3 = Q(1:end-1,:).*I(2:end,:)-I(1:end-1,:).*Q(2:end,:); % element multiplication
    auto4 = Q(1:end-1,:).*Q(2:end,:)+I(1:end-1,:).*I(2:end,:);
    for n2 = 1:NS-srange
        for n3 = 1:Ne-erange
            % Select the specific block where 2D autocorrelation is performed
            auto31 = sum(sum(auto3(n2:n2+srange-1,n3:n3+erange-1)));
            auto41 = sum(sum(auto4(n2:n2+srange-1,n3:n3+erange-1)));
            if auto41 == 0
                phi2(n2,n1,n3) = 0;
            else
                phi2(n2,n1,n3) = atan(auto31/auto41);
            end
        end
    end

    for n2 = 1:NS-srange
        for n3 = 1:Ne-erange
            numer = phi1(n2,n1,n3)/2/pi*fprf;
            denom = fdem+phi2(n2,n1,n3)/2/pi*fs_zHz;
            if denom ~= 0 
                v(n2,n1,n3) = c/2*numer/denom;
            end
        end
    end
end

if MedFiltFlag == 1
    for n = 1:Ne-erange+1
        v(:,:,n) = medfilt2(v(:,:,n),[3 3]);
    end
end
