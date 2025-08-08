function solidMatrices = solidContributionWithOutsideTissue(tube,material,descritization,circumferentialOrder)

DpqSolid = stiffnessTensorGenerationSolid(material);
[K_Solid, M_Solid] = solidStiffnessMassMatrixGeneration(tube,descritization,material, DpqSolid);
K_OutsideTissue = []; M_OutsideTissue = [];

if tube.OutsideTissueThickness >=1e-11
    DpqOutsideTissue = stiffnessTensorGenerationOutsideTissue(material);
    [K_OutsideTissue, M_OutsideTissue] = outsideTissueStiffnessMassMatrixGeneration(tube,descritization,material, DpqOutsideTissue);
end

[K, M] = assembleSolidOutsideTissue(K_Solid, M_Solid,K_OutsideTissue, M_OutsideTissue);

r = 1:3:size(K.Krr,1)-2; t = 2:3:size(K.Krr,1)-1; z = 3:3:size(K.Krr,1); rt = [r,t];
Zzrt = sparse(size(K.Krr,1)/3,size(K.Krr,1)/3*2);

K2 = K.Kzz;
K1 = (K.Krz + K.Ktz*circumferentialOrder + K.Kz);
K0 = (K.Krr + K.Krt*circumferentialOrder + K.Ktt*circumferentialOrder^2 + K.Kr + K.Kt*circumferentialOrder + K.Koo);
solidMatrices.K2 = full([K2(z,z) Zzrt; K1(rt,z) K2(rt,rt)]);
solidMatrices.K0 = full([K0(z,z) K1(z,rt); Zzrt' K0(rt,rt)]);
solidMatrices.M = full([M(z,z) Zzrt; Zzrt' M(rt,rt)]);

return