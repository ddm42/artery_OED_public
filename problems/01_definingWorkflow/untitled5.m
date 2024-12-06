






seed = 43;
meandist = 1/10000;
roi_dims = [-30,30;0,0;30,40]/1000; % m
amp_scale = 1;
roi = roi_genscat_MUST(meandist,roi_dims,amp_scale,seed);
[scatterers,amplitudes] = roi.create();
histogram(amplitudes)