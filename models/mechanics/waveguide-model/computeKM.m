function [K,M] = computeKM(tube,material,descritization,circumferentialOrder)

solidMatrices = solidContributionWithOutsideTissue(tube,material,descritization,circumferentialOrder);
insideFluidMatrices = insideFluidContribution(tube,material,descritization,circumferentialOrder);
outsideFluidMatrices = outsideFluidContribution(tube,material,descritization,circumferentialOrder);
eigenMatrices = fluidSolidInteraction(solidMatrices, insideFluidMatrices,outsideFluidMatrices,tube,material);
K.K0 = eigenMatrices.K0; K.K2 = eigenMatrices.K2; M = eigenMatrices.M;

return
