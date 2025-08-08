function Dpq = stiffnessTensorGenerationOutsideTissue(material)

if strcmp(material.veModel, 'Voigt')
    cs = sqrt(material.OutsideTissue.G0/material.wallDensity);
    cp = cs*sqrt((2-2*material.nu)/(1-2*material.nu));   % this is also Lame parameter

elseif strcmp(material.veModel, 'Fractional-Voigt')
    cs = sqrt(material.OutsideTissue.G1/material.wallDensity);
    cp = cs*sqrt((2-2*material.nu)/(1-2*material.nu));
end
rho = material.wallDensity;
Dpq = calculateStiffnessTensor(cp, cs, rho);

return


