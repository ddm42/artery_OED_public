function response = FullWaveSimulation(tube,material,descritization,xtGrid,approach)
% mathematics explained in Roy and Guddati 2022 "Full wave simulation..."
kMin = -10000; dk = 20; kMax = abs(kMin)-dk;
wMin = -4.e+5; dw = 40; wMax = abs(wMin)-dw;
descritization.kx = kMin:dk:kMax;
descritization.omega = wMin:dw:wMax;
[material,descritization] = BuildSafeTube(material,descritization);

Uwk = zeros(length(descritization.omega),length(descritization.kx));
x = 0:xtGrid.dx:xtGrid.xMax;
t = 0:xtGrid.dt:xtGrid.tMax;
if strcmp(approach, "Frequency-Domain") % Galerkin projection

    for circumferentialOrder = 0:descritization.highestCircumferentialOrder
        Uwk = Uwk + computeUwk(tube,material,descritization,circumferentialOrder);
    end
    indexZeroW = find(descritization.omega == 0);
    Uwk(indexZeroW,:) = 0.5*(Uwk(indexZeroW-1,:) + Uwk(indexZeroW+1,:));

    index = find(descritization.kx == 0);
    Uwk(:,index) = 0.5*(Uwk(:,index-1) + Uwk(:,index+1));
    Uxt = fftshift(ifft2(ifftshift(Uwk)));
    [X,T] = transformVariable(descritization.kx,descritization.omega);
    T = T(1:end-1);
    dt = T(2) - T(1);
    v = diff(Uxt,1,1)/dt;
    v = real(v);
    [x1,t1] = meshgrid(X,T);
    [x2,t2] = meshgrid(x,t);
    v = interp2(x1,t1,v,x2,t2);

elseif strcmp(approach, "Time-Domain") % More efficient Green's function approach, only for KV model. not fractional KV.
    Vtk = zeros(length(t),length(descritization.kx));
    for circumferentialOrder = 0:descritization.highestCircumferentialOrder
        Vtk = Vtk + computeVtk(tube,material,descritization,circumferentialOrder,t);
    end

    index = find(descritization.kx == 0);
    Vtk(:,index) = 0.5*(Vtk(:,index-1) + Vtk(:,index+1));

    Vtx = fftshift(ifft(ifftshift(Vtk,2),[],2),2);
    v = real(Vtx);
    [X,T] = transformVariable(descritization.kx,descritization.omega);
    [x1,t1] = meshgrid(X,t);
    [x2,t2] = meshgrid(x,t);
    v = interp2(x1,t1,v,x2,t2);
end

response.v = v;
response.t = t;
response.x = x;

return
