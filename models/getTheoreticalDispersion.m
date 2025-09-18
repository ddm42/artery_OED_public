function [c_p,vm_t,f_ls,super_mdl] = getTheoreticalDispersion(supermodel,Vdataset,f_range)
    %GETTHEORETICALDISPERSION calculates theoretical dispersion curve
    %   This function receives a supermodel with the listed submodels, a
    %   particle velocity matrix received from the Mayo Clinic, and a
    %   frequency range, and returns the dispersion curve computed from
    %   those particle velocities in a way that matches an observed
    %   dispersion curve.
    %
    %   Input:
    %   - supermodel - model_SuperModel containing all relevant submodels
    %   - Vdataset - MayoClinic velocity matrix that defines displacement 
    %                   function (see model_MayoData:data_in.V)
    %   - f_range - frequency range to filter dispersion curve 
    %   Output:
    %   - c_p - dispersion curve 
    %   - vm_t - particle velocities 
    %   - f_ls - frequency list
    
    arguments
        supermodel model_SuperModel
        Vdataset % MayoClinic velocity matrix that defines displacement function 
        % (see model_MayoData:data_in.V)
        f_range = 0 % [f_min,f_max]
    end

    % extract submodels
    mechanics_mdl = supermodel.getSubmodel("model_MayoData");
    atcr_mdl = supermodel.getSubmodel("model_Autocorrelation");
    fft_mdl = supermodel.getSubmodel("model_FFT");
    dispersion_mdl = supermodel.getSubmodel("model_DispersionCurve");
    xs = fft_mdl.data_out.fft_xs;
    zs = atcr_mdl.data_out.atcr_zs;
    ts = atcr_mdl.data_out.atcr_ts;
    
    % update mechanics model
    data_in2 = struct();
    data_in2.V = Vdataset;
    data_in2.verbose = 0;
    mechanics_mdl = mechanics_mdl.solve(data_in2);

    % calculate theoretical velocities
    vm_t = mechanics_mdl.get_velocities(xs,zs,ts,1);

    % calculate theoretical dispersion curve (ALT.)
    submodels = {fft_mdl,dispersion_mdl};
    super_mdl = model_SuperModel(submodels);
    data_in.atcr_xs = xs;
    data_in.atcr_zs = zs;
    data_in.atcr_ts = ts;
    data_in.vm = vm_t;
    super_mdl = super_mdl.solve(data_in);
    c_p = super_mdl.data_out.c_dispersion;
    f_ls = super_mdl.data_out.f_ls;

    % filter to f_range
    if f_range ~= 0
        f_ls_idx = f_ls >= f_range(1) & f_ls <= f_range(2);
        f_ls = f_ls(f_ls_idx);
        c_p = c_p(f_ls_idx);
    end
end

