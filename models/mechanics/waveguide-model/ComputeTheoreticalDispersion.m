function Cp = ComputeTheoreticalDispersion(w,tube,material,circumferentialOrder)
% mathematics explained in Astaneh et al. 2017 "Arterial waveguide model
% for SWE"

[material,descritization] = BuildSafeTube(material,[]);
[K,M] = computeKM(tube,material,descritization,circumferentialOrder);
if tube.OutsideTissueThickness >=1e-10
        SizeSolid = 3*((descritization.nDivS*descritization.orderS+descritization.nOutsideTissue*descritization.orderOutsideTissue)+1);
        zIndex = 1:1:SizeSolid/3; rIndex = SizeSolid/3+1:1:2*SizeSolid/3; tIndex = 2*SizeSolid/3+1:1:3*SizeSolid/3;
        rIndex = rIndex(descritization.nDivS*descritization.orderS+1+1:end)+descritization.orderFi*descritization.nDivFi+1;
        tIndex = tIndex (descritization.nDivS*descritization.orderS+1+1:end)+descritization.orderFi*descritization.nDivFi+1;
        zIndex = zIndex(descritization.nDivS*descritization.orderS+1+1:end)+descritization.orderFi*descritization.nDivFi+1;
        zrtIndex = [zIndex,rIndex,tIndex];
 end
for i = 1:length(w)
    if strcmp(material.veModel, 'Voigt')
        K0 = K.K0*(1 + 1i*material.Solid.tau*w(i));   K2 = K.K2*(1 + 1i*material.Solid.tau*w(i));
        if tube.OutsideTissueThickness >=1e-10
           K0(zrtIndex,zrtIndex) = K.K0(zrtIndex,zrtIndex)*(1 + 1i*material.Solid.tau*w(i));
           K2(zrtIndex,zrtIndex) = K.K2(zrtIndex,zrtIndex)*(1 + 1i*material.Solid.tau*w(i));
        end

    elseif strcmp(material.veModel, 'Fractional-Voigt')
        G2 = material.Solid.G0/material.Solid.G1;
        K0 = K.K0*(G2 + (1i*w(i)).^material.Solid.alpha);   K2 = K.K2*(G2 + (1i*w(i)).^material.Solid.alpha);

        if tube.OutsideTissueThickness >=1e-10
            G2 = material.OutsideTissue.G0 / material.OutsideTissue.G1;
           K0(zrtIndex,zrtIndex) = K.K0(zrtIndex,zrtIndex)*(G2 + (1i*w(i)).^material.OutsideTissue.alpha);
           K2(zrtIndex,zrtIndex) = K.K2(zrtIndex,zrtIndex)*(G2 + (1i*w(i)).^material.OutsideTissue.alpha);
        end
    end
    kz = sqrt(eig(K0-(w(i)^2)*M, -K2)); % Spatial wave number
    Cp(:,i) = filterCp(kz, w(i));
end
Cp = Cp(2:4,:);

end