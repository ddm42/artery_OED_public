function makeMayoPlots(super_model, fn, f_range, k_range)
%PLOTLIKEMAYO Making Left and Right Wave Plots like Mayo using pre-computed bidirectional data
%
% Inputs:
%   super_model - model_SuperModel containing bidirectional FFT and dispersion models
%   fn - starting figure number (optional, default = 1)

arguments
    super_model model_SuperModel
    fn (1,1) {mustBePositive,mustBeInteger} = 1
    f_range (1,2) double = [100,600]
    k_range (1,2) double = [100,300]
end

% Extract the required models from SuperModel
fft_mdls = super_model.getSubmodel('model_NUFFT', false); % get all NUFFT models
fft_mdlL = fft_mdls{1}; % left model (first one)
fft_mdlR = fft_mdls{2}; % right model (second one)

dspn_mdls = super_model.getSubmodel('model_DispersionMax', false); % get all dispersion models
dspn_mdlL = dspn_mdls{1}; % left dispersion
dspn_mdlR = dspn_mdls{2}; % right dispersion

% Get autocorrelation model for combined spacetime data
vpm = fft_mdlL.data_out.vm_spacetime; % This should exist from FFT base class

%% Get coordinate data
ts_spacetime = fft_mdlL.data_out.fft_ts;
xp = fft_mdlL.data_out.fft_xs;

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

%% Use pre-computed dispersion data instead of manual FFT analysis
% Get dispersion curves from the pre-computed models
f_lsL = dspn_mdlL.data_out.f_ls;
c_dispersionL = dspn_mdlL.data_out.c_dispersion;
f_lsR = dspn_mdlR.data_out.f_ls;
c_dispersionR = dspn_mdlR.data_out.c_dispersion;

% Get k-space data from FFT models
VFT1 = fft_mdlL.data_out.vm_kspace;
VFT2 = fft_mdlR.data_out.vm_kspace;
kxp_L = fft_mdlL.data_out.k_ls;
fp_L = fft_mdlL.data_out.f_ls;
kxp_R = fft_mdlR.data_out.k_ls;
fp_R = -fft_mdlR.data_out.f_ls;
kf_L = dspn_mdlL.data_out.k_f;
kf_R = dspn_mdlR.data_out.k_f;

% For spacetime visualization, split the velocity data at center
center_idx = round(length(xp)/2);
vF1 = flipud(vpm(1:center_idx,:))'; % left traveling wave
vF2 = vpm(center_idx:end,:)'; % right traveling wave
xc = xp(center_idx:end);

% if isprop(dspn_mdlR,'c_max')
%     c_max = dspn_mdlR.c_max;
% else
%     c_max = 10;
% end

%% Plot with k-space identification and dispersion curves using pre-computed data
figure(fn)
subplot(321)
imagesc(1e3*xc,1e3*ts_spacetime,vF1);
xlabel('\bfx, mm');ylabel('\bfTime, ms');
title('\bfVelocity, Left Wave');set(gca, 'FontWeight', 'bold');
subplot(322)
imagesc(1e3*xc,1e3*ts_spacetime,vF2);
xlabel('\bfx, mm');ylabel('\bfTime, ms');
title('\bfVelocity, Right Wave');set(gca, 'FontWeight', 'bold');
subplot(323)
imagesc(fp_L,kxp_L,abs(VFT1));hold on;
plot(fp_L,kf_L,'wo');
axis([f_range k_range]);axis xy
xlabel('\bfFrequency, Hz');ylabel('\bfk, 1/m')
title('\bfLeft Wave - K-space');set(gca, 'FontWeight', 'bold');
subplot(324)
imagesc(fp_R,kxp_R,abs(VFT2));hold on;
plot(fp_R,kf_R,'wo');
axis([f_range k_range]);axis xy
xlabel('\bfFrequency, Hz');ylabel('\bfk, 1/m')
title('\bfRight Wave - K-space');set(gca, 'FontWeight', 'bold');
subplot(325)
% Plot pre-computed dispersion curve (left)
plot(f_lsL,c_dispersionL,'b');grid;xlim(f_range);%ylim([0 c_max]);
xlabel('\bfFrequency, Hz');ylabel('\bfc, m/s')
title('\bfLeft Wave - Phase Velocity');set(gca, 'FontWeight', 'bold');
subplot(326)
% Plot pre-computed dispersion curve (right)
plot(f_lsR,c_dispersionR,'b');grid;xlim(f_range);%ylim([0 c_max]);
xlabel('\bfFrequency, Hz');ylabel('\bfc, m/s')
title('\bfRight Wave - Phase Velocity');set(gca, 'FontWeight', 'bold');

end

