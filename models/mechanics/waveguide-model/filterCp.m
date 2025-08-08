function Cp = filterCp(kz, w)

cFo = sqrt(2.2e+6); % Fluid Pressure Wave velocity
kzTol = 0.7; %0.6      
Cp = zeros(100,1);
kz(abs(kz) == Inf) = 0;   
kz(real(kz) < 0) = 0;
kz(real(kz) < w/cFo/.99) = 0;
kz(abs(imag(kz))./abs(kz) > kzTol) = 0;
[kSort] = sort(real(kz),'descend');
[~,~,kSort] = find(kSort);
Cp(1:length(kSort),1) = w./kSort;
if Cp(1) > 0.1
    Cp(2:4) = Cp(1:3);
    Cp(1) = 0;
end

return