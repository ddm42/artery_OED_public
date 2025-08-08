function Uwk = computeUwk(tube,material,descritization,m)
% mathematics explained in Roy and Guddati 2022 "Full wave simulation..."

arf = characterizeARFfourierDomain(descritization.kx,descritization.omega);
[K,M] = computeKM(tube,material,descritization,m);
F = computeForce(tube,descritization);
Uwk = zeros(length(descritization.omega),length(descritization.kx));
kx = descritization.kx;
Mmat = M; 
nodeFi= descritization.nDivFi*descritization.orderFi+1;
 nodeS= nodeFi+3*(descritization.orderS*descritization.nDivS+1);
zrtIndexGPU = [];
if tube.OutsideTissueThickness >=1e-10
    SizeSolid = 3*((descritization.nDivS*descritization.orderS+descritization.nOutsideTissue*descritization.orderOutsideTissue)+1);
    zIndex = 1:1:SizeSolid/3; rIndex = SizeSolid/3+1:1:2*SizeSolid/3; tIndex = 2*SizeSolid/3+1:1:3*SizeSolid/3;
    rIndex = rIndex(descritization.nDivS*descritization.orderS+1+1:end)+descritization.orderFi*descritization.nDivFi+1;
    tIndex = tIndex (descritization.nDivS*descritization.orderS+1+1:end)+descritization.orderFi*descritization.nDivFi+1;
    zIndex = zIndex(descritization.nDivS*descritization.orderS+1+1:end)+descritization.orderFi*descritization.nDivFi+1;
    zrtIndex = [zIndex,rIndex,tIndex];
    zrtIndexGPU = gpuArray(zrtIndex);
end

if strcmp(material.veModel, 'Voigt')
    parfor i = 1:length(kx)
        Kmat = (kx(i)^2) * K.K2 + K.K0;
        [eigVec, eigVal] = eig(Kmat, Mmat);
        force = arf.ftheta(m + 1) * arf.fkx(i) * F.nodalForceContrib / tube.SolidThickness;
        omegaValEig = sqrt(diag(eigVal));
        indexNormal = real(omegaValEig) ~= 0;
        eigVec = eigVec(:, indexNormal);

        Ki = sum(conj(eigVec) .* (Kmat * eigVec), 1);
        Mi = sum(conj(eigVec) .* (Mmat * eigVec), 1);
        Fi = eigVec' * force;

        KiGPU = gpuArray(Ki);
        MiGPU = gpuArray(Mi);
        FiGPU = gpuArray(Fi);
        omegaGPU = gpuArray(descritization.omega(:));
        fomegaGPU = gpuArray(arf.fomega(:));
        tauSolidGPU = gpuArray(material.Solid.tau);
        tauOutsideTissueGPU = gpuArray(material.OutsideTissue.tau);

        denominatorGPU = KiGPU .* (1 + 1i * tauSolidGPU * omegaGPU) - (omegaGPU.^2) .* MiGPU;

        if tube.OutsideTissueThickness >=1e-10
            denominatorGPU(:,zrtIndexGPU) = KiGPU(zrtIndexGPU) .* (1 + 1i * tauOutsideTissueGPU * omegaGPU(:)) - omegaGPU(:).^2 .* MiGPU(zrtIndexGPU);
        end

        UwiGPU = (fomegaGPU * conj(FiGPU.')) ./ denominatorGPU;
        phiExtractedGPU = gpuArray(eigVec(F.nodalForceIndex, :));
        phiRGPU = conj(phiExtractedGPU);
        phiRGPU([1, end], :) = 0.5 * phiRGPU([1, end], :);
        phiRAveragedGPU = sum(phiRGPU, 1) / (size(phiRGPU, 1) - 1);
        UwGPU = UwiGPU * phiRAveragedGPU.';
        Uw = gather(UwGPU);
        Uwk(:, i) = Uw;
    end

elseif strcmp(material.veModel, 'Fractional-Voigt')

    parfor i = 1:length(kx)
        Kmat = (kx(i)^2) * K.K2 + K.K0;
        [eigVec, eigVal] = eig(Kmat, Mmat);
        force = arf.ftheta(m + 1) * arf.fkx(i) * F.nodalForceContrib / tube.SolidThickness;
        omegaValEig = sqrt(diag(eigVal));
        indexNormal = real(omegaValEig) ~= 0;
        eigVec = eigVec(:, indexNormal);

        Ki = sum(conj(eigVec) .* (Kmat * eigVec), 1);
        Mi = sum(conj(eigVec) .* (Mmat * eigVec), 1);
        Fi = eigVec' * force;

        KiGPU = gpuArray(Ki);
        MiGPU = gpuArray(Mi);
        FiGPU = gpuArray(Fi);
        omegaGPU = gpuArray(descritization.omega(:));
        fomegaGPU = gpuArray(arf.fomega(:));
        G2SolidGPU = gpuArray(material.Solid.G0 / material.Solid.G1);
        alphaSolidGPU = gpuArray(material.Solid.alpha);
        denominatorGPU = KiGPU .* (G2SolidGPU + (1i * omegaGPU).^alphaSolidGPU) - (omegaGPU.^2) .* MiGPU;

        if tube.OutsideTissueThickness >=1e-10
            G2OutsideTissueGPU = material.OutsideTissue.G0 / material.OutsideTissue.G1;
            alphaTissueGPU = gpuArray(material.OutsideTissue.alpha);
            denominatorGPU(:,zrtIndexGPU) = KiGPU(zrtIndexGPU) .* (G2OutsideTissueGPU + (1i * omegaGPU).^alphaTissueGPU) - omegaGPU.^2 .* MiGPU(zrtIndexGPU);
        end
        UwiGPU = (fomegaGPU * conj(FiGPU.')) ./ (denominatorGPU);
        phiExtractedGPU = gpuArray(eigVec(F.nodalForceIndex, :));
        phiRGPU = conj(phiExtractedGPU);
        phiRGPU([1, end], :) = 0.5 * phiRGPU([1, end], :);
        phiRAveragedGPU = sum(phiRGPU, 1) / (size(phiRGPU, 1) - 1);
        UwGPU = UwiGPU * phiRAveragedGPU.';
        Uw = gather(UwGPU);
        Uwk(:, i) = Uw;
    end
elseif strcmp(material.veModel, 'Standard-Solid')

    parfor i = 1:length(kx)
        Kmat = (kx(i)^2) * K.K2 + K.K0;
        [eigVec, eigVal] = eig(Kmat, Mmat);
        force = arf.ftheta(m + 1) * arf.fkx(i) * F.nodalForceContrib / tube.SolidThickness;
        omegaValEig = sqrt(diag(eigVal));
        indexNormal = real(omegaValEig) ~= 0;
        eigVec = eigVec(:, indexNormal);

        Ki = sum(conj(eigVec) .* (Kmat * eigVec), 1);
        Mi = sum(conj(eigVec) .* (Mmat * eigVec), 1);
        Fi = eigVec' * force;

        KiGPU = gpuArray(Ki);
        MiGPU = gpuArray(Mi);
        FiGPU = gpuArray(Fi);
        omegaGPU = gpuArray(descritization.omega(:));
        fomegaGPU = gpuArray(arf.fomega(:));
        tauSolidGPU = gpuArray(material.Solid.tau);
        tauOutsideTissueGPU = gpuArray(material.OutsideTissue.tau);
        denominatorGPU = KiGPU .*((1+1i*omegaGPU*tauSolidGPU*(material.Solid.G0+material.Solid.G1)/material.Solid.G0)./(1+1i*omegaGPU*tauSolidGPU))...
        - (omegaGPU.^2) .* MiGPU;

        if tube.OutsideTissueThickness >=1e-10
           denominatorGPU(:,zrtIndexGPU) = KiGPU(zrtIndexGPU) .*...
           (((1+1i*omegaGPU*tauOutsideTissueGPU*(material.OutsideTissue.G0+material.OutsideTissue.G1)/material.OutsideTissue.G0) ...
           ./(1+1i*omegaGPU*tauOutsideTissueGPU)))...
           - (omegaGPU.^2) .* MiGPU;
        end
        UwiGPU = (fomegaGPU * conj(FiGPU.')) ./ (denominatorGPU);
        phiExtractedGPU = gpuArray(eigVec(F.nodalForceIndex, :));
        phiRGPU = conj(phiExtractedGPU);
        phiRGPU([1, end], :) = 0.5 * phiRGPU([1, end], :);
        phiRAveragedGPU = sum(phiRGPU, 1) / (size(phiRGPU, 1) - 1);
        UwGPU = UwiGPU * phiRAveragedGPU.';
        Uw = gather(UwGPU);
        Uwk(:, i) = Uw;
    end
else
    error('Bad typing');
end

return