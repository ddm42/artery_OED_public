% model_cls
%
% model class - defines solve function
%       can also store different types of data
%
% defines a method "solve"
%   data_in:  input - generic input argument (ideally receives one argument)
%   data_out: output - generic output argument (ideally returns one output)
% 

classdef model_KV_DispersionCurve < model_ParentClass
    % model that calculates the dispersion curve from a Kelvin-Voigt
    % material model
    properties
        f_ls % cycles/s
        w_ls % rad/s
        w_ls_sqd % w_ls squared
        rho = 1000 % kg/m^3
    end
    methods
        function obj = model_KV_DispersionCurve(f_ls)
            mustBeVector(f_ls)
            f_ls = reshape(f_ls,[],1);
            obj.f_ls = f_ls;
            obj.w_ls = f_ls*2*pi;
            obj.w_ls_sqd = obj.w_ls.^2;
        end
    end
    methods (Access=protected)
        function obj = doSolve(obj,data_in)
            assert(isfield(data_in,'mu_1'))
            assert(isfield(data_in,'mu_2'))
            assert(isscalar(data_in.mu_1))
            assert(isscalar(data_in.mu_2))
            
            mu1 = data_in.mu_1; % Make sure it's in Pa not kPa
            mu2 = data_in.mu_2;
            mu1_sqd = mu1^2;
            mu2_sqd = mu2^2;

            obj.data_out.kv_f_ls = obj.f_ls;
            obj.data_out.kv_c_dispersion =...
                sqrt(2*(mu1_sqd+obj.w_ls_sqd*mu2_sqd)./obj.rho./ ...
                (mu1+sqrt(mu1_sqd+obj.w_ls_sqd*mu2_sqd)));
        end
    end
    methods (Access=public)
        function [F,G,H] = solve4estimation(obj,mu)
            % Input checking
            assert(iscolumn(mu))
            assert(length(mu)==2)
            omega = obj.w_ls;
            assert(iscolumn(omega))
            Nl = length(omega);
            Ni = 2;
            
            % Calculate function
            p = mu(1)^2 + omega.^2 .* mu(2)^2;
            q = sqrt(p);
            g = obj.rho .* (mu(1) + q);
            h = 2 * p;
            F = sqrt(h ./ g);
            
            % Calculate 1st order derivatives
            if (nargout >= 2)
                dpdmu = zeros(Nl,Ni);
                dpdmu(:,1) = 2 * mu(1);
                dpdmu(:,2) = 2 * omega.^2 .* mu(2);
    
                r = 0.5 * (p).^(-1/2);
                dqdmu = r .* dpdmu;
                a = sqrt(g ./ h);
    
                dgdmu = zeros(Nl,Ni);
                dgdmu(:,1) = obj.rho .* (1 + dqdmu(:,1)); 
                dgdmu(:,2) = obj.rho .* dqdmu(:,2);
    
                dhdmu = 2 * dpdmu;
    
                b = (h .* dgdmu - g .* dhdmu) ./ h.^2;
                c = -(h./g).^2 .*b;
                G = 0.5 * a .* c;
            end
            
            % Calculate 2nd order derivatives
            if (nargout >= 3)
                dadmu = b./2./a;
                drdmu = -0.25.*(p).^(-3/2).*dpdmu;
    
                dpdmudmu = zeros(Nl,Ni,Ni);
                dpdmudmu(:,1,1) = 2;
                dpdmudmu(:,1,2) = 0;
                dpdmudmu(:,2,1) = 0;
                dpdmudmu(:,2,2) = 2.*omega.^2;
    
                dqdmudmu = drdmu.*reshape(dpdmu,Nl,1,Ni) + r.*dpdmudmu;
                dgdmudmu = obj.rho*dqdmudmu;
                dhdmudmu = 2*dpdmudmu;
    
                f = (h .* dgdmudmu + reshape(dhdmu,Nl,1,Ni) .* dgdmu) - (g .* dhdmudmu + reshape(dgdmu,Nl,1,Ni) .* dhdmu);
                dbdmu = (h.^2 .* f - (h .* dgdmu - g .* dhdmu) .* (2 * h .* reshape(dhdmu,Nl,1,Ni))) ./ h.^4;
                dcdmu = -2.*h./g.*reshape(c,Nl,1,Ni).*b - (h./g).^2.*dbdmu;
    
                H = 0.5.*(a.*dcdmu+c.*reshape(dadmu,Nl,1,Ni));
            end

        end
        function visualize_dispersion_curve(obj)
            plot(obj.data_out.kv_f_ls,obj.data_out.kv_c_dispersion)
            xlabel("frequency (cycles/s)")
            ylabel("wavespeed (m/s)")
        end
    end
end




















