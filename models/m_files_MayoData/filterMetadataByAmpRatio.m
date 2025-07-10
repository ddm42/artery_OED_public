function [row_ids,mask] = filterMetadataByAmpRatio(elasVal,viscVal,f_0,r_0,Rthr)
    % FILTERMETADATA filters table created by MayoData_postprocessing based on
    % remaining amplitude ratio at given frequency and distance from source due to
    % shear wave attenuation in Kelvin-Voigt material model
    arguments
        elasVal % [kPa] shear elasticity vector
        viscVal % [Pa-s] shear viscosity vector
        f_0 % [Hz] frequency of interest
        r_0 % [cm] distance from source
        Rthr % [ratio] amplitude ratio
    end

    % compute alpha(f) [Np/cm]
    mu1 = 1000*(elasVal); % (CONVERT kPa-->Pa)
    mu2 = viscVal; % Pa-s
    mu1_sqd = mu1.^2;
    mu2_sqd = mu2.^2;
    w_0 = 2*pi*f_0; % 
    w_0_sqd = w_0^2;
    rho = 1000; % kg/m^3

    num = rho.*w_0_sqd.*(sqrt(mu1_sqd+w_0_sqd.*mu2_sqd)-mu1);
    dnm = 2*(mu1_sqd+w_0_sqd.*mu2_sqd);
    alpha = sqrt(num./dnm);

    % compute associated amplitude ratios at r
    r_0 = r_0/100; % [cm]-->[m]
    R = exp(-alpha*r_0);

    % find remaining rows
    mask = R>Rthr;
    row_ids = find(mask);
end

