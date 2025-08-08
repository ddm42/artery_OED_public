function Dpq = stiffnessTensorGenerationSolid(material)

if strcmp(material.veModel, 'Voigt')
    cs = sqrt(material.Solid.G0/material.wallDensity);
    cp = cs*sqrt((2-2*material.nu)/(1-2*material.nu));   % this is also Lame parameter

elseif strcmp(material.veModel, 'Fractional-Voigt')
    cs = sqrt(material.Solid.G1/material.wallDensity);
    cp = cs*sqrt((2-2*material.nu)/(1-2*material.nu));

elseif strcmp(material.veModel, 'Standard-Solid')
    cs = sqrt(material.Solid.G0/material.wallDensity);
    cp = cs*sqrt((2-2*material.nu)/(1-2*material.nu));

end

rho = material.wallDensity;
Dpq = calculateStiffnessTensor(cp, cs, rho);

return


