function [x,t] = transformVariable(kx,omega)

nKx = length(kx); 
nOmega = length(omega);
dKx = kx(2) - kx(1); 
dOmega = omega(2) - omega(1);

xMax = pi/dKx;
dx = 2*xMax/nKx;
x = (-nKx/2:nKx/2-1)*dx;

tMax = pi/dOmega;
dt = 2*tMax/nOmega;
t = (-nOmega/2:nOmega/2-1)*dt;

end
