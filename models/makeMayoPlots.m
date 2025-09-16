function makeMayoPlots(fft_model,fn)
%PLOTLIKEMAYO Making Left and Right Wave Plots like Mayo

arguments
    fft_model model_FFT
    fn (1,1) {mustBePositive,mustBeInteger} = 1
end

vpm = fft_model.data_out.vm_spacetime;

%% Figure 1: V spacetime
ts_spacetime = fft_model.data_out.ts;
xp = fft_model.data_out.xs;

figure(fn)
subplot(211)
imagesc(1e3*xp,1e3*ts_spacetime,1e3*vpm');
ylabel('\bfTime, ms');xlabel('\bfx, mm');
[h] = colorbar;set(get(h,'YLabel'),'String','\bfVelocity, mm/s')
title('\bfVelocity');set(gca, 'FontWeight', 'bold');
subplot(212) % velocity for every 5th image line
plot(1e3*ts_spacetime,1e3*vpm(64:5:end,:),'Linewidth',1.5);grid;
xlabel('\bfTime, ms');ylabel('\bfVelocity, mm/s');
title('\bfVelocity, Right Wave');set(gca, 'FontWeight', 'bold');
fn = fn + 1;

%% K-space Analysis
vF1 = flipud(vpm(1:64,:))'; % left traveling wave
vF2 = vpm(64:end,:)'; % right traveling wave
xc = xp(64:end);

PaddingFactor = 1024; % FFT zero padding
VFT1 = fftshift(fft2(vF1',PaddingFactor,PaddingFactor)); % 2D spectrum of propagating wave
VFT2 = fftshift(fft2(vF2',PaddingFactor,PaddingFactor)); % 2D spectrum of propagating wave

Ts = ts_spacetime(2)-ts_spacetime(1);
fprf = 1/Ts;
fp = linspace(-fprf/2,fprf/2,PaddingFactor); % Temporal frequency vector
dkx = 1/max(xp); % Spatial k-space resolution
dx = xp(2)-xp(1); % Spatial resolution
kxp = linspace(-1/(2*dx),1/(2*dx),PaddingFactor); % Spatial frequency vector

% Display of Wave Data
fcp = 1000;
kxcp = 500;

Threshold = 0.15; % Threshold is set to reduce noise points

% Phase velocity estimation
[HFa11,HFa21,VFa11,VFa21,HFma1,VFma1,VF1m1] = KSpaceDispersionExtraction(VFT1,Threshold); % right-side
[HFa12,HFa22,VFa12,VFa22,HFma2,VFma2,VF1m2] = KSpaceDispersionExtraction(VFT2,Threshold); % left-side
cK1 = fp./(kxp(VFma1));
cK2 = fp./(kxp(VFma2));

%% Plot with k-space identification and dispersion curves
figure(fn)
subplot(321)
imagesc(1e3*xc,1e3*ts_spacetime,vF1);
xlabel('\bfx, mm');ylabel('\bfTime, ms');
title('\bfVelocity, Right Wave');set(gca, 'FontWeight', 'bold');
subplot(322)
imagesc(1e3*xc,1e3*ts_spacetime,vF2);
xlabel('\bfx, mm');ylabel('\bfTime, ms');
title('\bfVelocity, Right Wave');set(gca, 'FontWeight', 'bold');
subplot(323)
imagesc(fp,kxp,flipud(abs(VFT1)));hold on;
% plot(fp,kxp(VFma1),'wo');
axis([0 fcp 0 kxcp]);axis xy
xlabel('\bfFrequency, Hz');ylabel('\bfk, 1/m')
title('\bfLeft Wave - K-space');set(gca, 'FontWeight', 'bold');
subplot(324)
imagesc(fp,kxp,flipud(abs(VFT2)));hold on;
plot(fp,kxp(VFma2),'wo');axis([0 fcp 0 kxcp]);axis xy
xlabel('\bfFrequency, Hz');ylabel('\bfk, 1/m')
title('\bfRight Wave - K-space');set(gca, 'FontWeight', 'bold');
subplot(325)
plot(fp,cK1,'b');grid;xlim([0 fcp])
xlabel('\bfFrequency, Hz');ylabel('\bfc, m/s')
title('\bfLeft Wave - Phase Velocity');set(gca, 'FontWeight', 'bold');
subplot(326)
plot(fp,cK2,'b');grid;xlim([0 fcp])
xlabel('\bfFrequency, Hz');ylabel('\bfc, m/s')
title('\bfRight Wave - Phase Velocity');set(gca, 'FontWeight', 'bold');
fn = fn + 1;




end

