% to calculate how many scatterers I need
data_out = experiment_mdl.data_out;
xs = data_out.xs;
zs = data_out.zs;

d_img_x = xs(end)-xs(1);
d_img_z = zs(end)-zs(1);
A_img = d_img_z*d_img_x;


scat_per_area = 1.6467e+08; % (scatterers/m^2) <----- came from FWHM_calculation.m (simulation with one scatterer)
N_scat_reqd = A_img*scat_per_area



%%
% Fc = 0.4;
% N = 100;
% Hf = fdesign.lowpass('N,Fc',N,Fc);
% 
% Hd1 = design(Hf,'window','window',@hamming,SystemObject=true);
% Hd2 = design(Hf,'window','window',{@chebwin,50}, ...
%             SystemObject=true);
% filterAnalyzer(Hd1,Hd2,FilterNames=["HammingWindowDesign","DolphChebyshevWindowDesign"]);
% % Hf.FilterOrder = 200;
% % Hd3 = design(Hf,'window','window',{@chebwin,50},...
% %             SystemObject=true);
% % filterAnalyzer(Hd2,Hd3,FilterNames=["DolphChebyshevWindowDesignOrder100","DolphChebyshevWindowDesignOrder200"]);