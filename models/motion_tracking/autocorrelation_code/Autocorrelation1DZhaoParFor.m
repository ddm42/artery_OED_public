function v = Autocorrelation1DZhaoParFor(IQ,c,fprf,fdem,Twin,Zwin,MedFiltFlag)

%% Open matlabpool
if (matlabpool('size') == 0)
  matlabpool
end

[NS,NL,Ne] = size(IQ);
erange = Twin;                   % Time window
srange = Zwin;                   % Depth (z axis) window
% auto1 = zeros(NS,Ne-1);       % Denominator of the 1D autocorrelation function
% auto2 = auto1;                % Numerator of the 1D autocorrelation function
v = zeros(NS-srange+1,NL,Ne-erange+1);   % Estimated velocity

parfor n1 = 1:NL
    % clc;[n1 NL]
    IQ1 = squeeze(IQ(:,n1,:));
    % Calculate the whole autocorrelation matrix prior to window selection
    I = real(IQ1);
    Q = imag(IQ1);
    auto1 = Q(:,1:end-1).*I(:,2:end)-I(:,1:end-1).*Q(:,2:end);
    auto2 = Q(:,1:end-1).*Q(:,2:end)+I(:,1:end-1).*I(:,2:end);
    for n2 = 1:NS-srange
        for n3 = 1:Ne-erange
            % Select the specific block where 2D autocorrelation is performed
            auto11 = sum(sum(auto1(n2:n2+srange-1,n3:n3+erange-1)));
            auto21 = sum(sum(auto2(n2:n2+srange-1,n3:n3+erange-1)));
            if auto21 == 0
                v(n2,n1,n3) = 0;
            else
                v(n2,n1,n3) = atan(auto11/auto21)*c*fprf/(4*pi*fdem);
            end
        end
    end
end

if MedFiltFlag == 1
    for n = 1:Ne-erange+1
        v(:,:,n) = medfilt2(v(:,:,n),[3 3]);
    end
end
