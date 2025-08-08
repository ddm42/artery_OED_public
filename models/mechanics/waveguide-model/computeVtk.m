function Vtk = computeVtk(tube,material,descritization,m,t)
arf = characterizeARFfourierDomain(descritization.kx,descritization.omega);
index1 = find(t <= arf.tWidth);
index2 = find(t > arf.tWidth);
[K,M] = computeKM(tube,material,descritization,m);
F = computeForce(tube,descritization);
kx = descritization.kx;
Vtk = zeros(length(t),length(kx));
Mmat = M;

% length(kx) is the size of the matrix in Eq.20, which is number of radial
% modes associated with a given (frequency, wavenumber, and circumferential
% order) triplet
parfor i = 1: length(kx)
    Vt = zeros(length(t), 1);
    Kmat = kx(i)^2 * K.K2 + K.K0;
    [eigVec, eigVal] = eig(Kmat, Mmat);
    force = arf.ftheta(m+1) * arf.fkx(i) * F.nodalForceContrib / tube.SolidThickness;

    omegaValEig = (diag(eigVal)).^(1/2);
    indexNormal = find(real(omegaValEig) ~= 0);
    omegaValEig = omegaValEig(indexNormal);
    eigVec = eigVec(:, indexNormal);


    Ki = sum(conj(eigVec) .* (Kmat * eigVec), 1);
    Mi = sum(conj(eigVec) .* (Mmat * eigVec), 1);
    Fi = eigVec' * force;

    Ci = (material.Solid.tau * Ki);
    if tube.OutsideTissueThickness >=1e-10
        SizeSolid = 3*((descritization.nDivS*descritization.orderS+descritization.nOutsideTissue*descritization.orderOutsideTissue)+1);
        zIndex = 1:1:SizeSolid/3; rIndex = SizeSolid/3+1:1:2*SizeSolid/3; tIndex = 2*SizeSolid/3+1:1:3*SizeSolid/3;
        rIndex = rIndex(descritization.nDivS*descritization.orderS+1+1:end)+descritization.orderFi*descritization.nDivFi+1;
        tIndex = tIndex (descritization.nDivS*descritization.orderS+1+1:end)+descritization.orderFi*descritization.nDivFi+1;
        zIndex = zIndex(descritization.nDivS*descritization.orderS+1+1:end)+descritization.orderFi*descritization.nDivFi+1;
        zrtIndex = [zIndex,rIndex,tIndex];
        Ci(zrtIndex) = material.OutsideTissue.tau*Ki(zrtIndex);
    end

    Wi = sqrt(4 * Mi .* Ki - Ci.^2) ./ (2 * Mi);
    xi = Ci ./ (2 * Mi);


    Vti_index1 = exp(-t(index1).' * xi) .* sin(t(index1).' * Wi);
    Vti_index2 = exp(-t(index2).' * xi) .* sin(t(index2).' * Wi) ...
        - exp(-xi .* (t(index2).' - arf.tWidth)) .* sin(Wi .* (t(index2).' - arf.tWidth));

    Vti = zeros(length(t), length(omegaValEig));
    Vti(index1, :) = Vti_index1;
    Vti(index2, :) = Vti_index2;
    Vti(isnan(Vti)) = 0;
    Vti(isinf(Vti)) = 0;

    % this is where we extract only the values along the outer wall
    phiExtracted = eigVec(F.nodalForceIndex, :);
    phiR = conj(phiExtracted);

    phiR(1, :) = 0.5 * phiR(1, :);
    phiR(end, :) = 0.5 * phiR(end, :);
    phiRAveraged = 1 / (size(phiR, 1) - 1) * sum(phiR, 1);

    scaling_factors = (Fi .* phiRAveraged') ./ (Mi' .* Wi');

    Vt = Vti * scaling_factors;

    Vtk(:, i) = Vt;
end
return