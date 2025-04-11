function [c_p,vm_t,f_ls] = getTheoreticalDispersion(xs, zs, ts, mechanics_mdl,fft_mdl,dispersion_mdl)
    %GETTHEORETICALDISPERSION calculates theoretical dispersion curve
    %   This function receives a grid of points, displacement function/field,
    %   and computes velocity field and dispersion curve.
    %
    %   Input:
    %   - Grid of points for velocity calculation comes from autocorrelation model
    %       - xs = atcr_mdl.data_out.xs
    %       - zs = atcr_mdl.data_out.zs
    %       - ts = atcr_mdl.data_out.ts
    %   - mechanics_mdl - mechanics model with "get_velocities" function implemented
    %   - fft_mdl - FFT model
    %   - dispersion_mdl - dispersion curve model
    %   Output:
    %   - c_p - dispersion curve
    %   - vm_t - particle velocities 
    %   - f_ls - frequency list
    arguments
        xs {mustBeVector}
        zs {mustBeVector}
        ts {mustBeVector}
        mechanics_mdl model_Mechanics
        fft_mdl model_FFT
        dispersion_mdl model_DispersionCurve
    end

    % calculate theoretical velocities
    vm_t = mechanics_mdl.get_velocities(xs,zs,ts,1);

    % calculate theoretical dispersion curve (ALT.)
    submodels = {fft_mdl,dispersion_mdl};
    super_mdl = model_SuperModel(submodels);
    data_in.xs = xs;
    data_in.zs = zs;
    data_in.ts = ts;
    data_in.vm = vm_t;
    super_mdl = super_mdl.solve(data_in);
    c_p = super_mdl.data_out.c_dispersion;
    f_ls = super_mdl.data_out.f_ls;
end

