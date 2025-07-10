% dsp_class
%
% displacement class - defines a displacement function of time for 
% a set of initial positions
%
% defines a method "displace"
%   input:  X - initial positions
%           t - current time
%   output: u - displacement (same dimensions as X)
% 
classdef dsp_MayoData < dsp_ParentClass
    % displacement function defined by Mayo SAFE simulation
    properties
        xs % vector of x-coordinates corresponding to rows of U
        ts % vector of time values corresponding to columns of U
        U {mustBeNumeric} % matrix of displacements [Nx,Nt]
    end
    methods
        function obj = dsp_MayoData(xs,ts,U)
            % make sure length (xs) is equivalent to length of U matrix
            assert(length(xs)==size(U,1))
            
            obj.xs = xs;
            obj.ts = ts;
            obj.U = U;
        end
        function u = displace(obj,X,t)
            Ns = size(X,1);
            u = zeros(Ns,3);
            
            % interpolate between data points
            u(:,3) = obj.get_depth_displacements(t,X(:,1));

            % prevent extrapolation
            assert(~sum(isnan(u(:,3)))); 
        end
        function u_z = get_depth_displacements(obj,ts,xs)
            % if length(xs)==length(ts), then they are treated as scatterered points in 2D space
            assert(length(xs)~=length(ts)) 

            % interpolate between data points
            u_z = interp2(obj.ts,obj.xs,obj.U,ts,xs);
        end
        function visualize_spacetime(obj,xs,ts)
            % Input:
            %   xs,ts = coordinate vectors for the image
            
            % Input checks
            assert(max(ts)<=max(obj.ts),"displacement requested outside Mayo Clinic time range.")
            assert(min(ts)>=min(obj.ts),"displacement requested outside Mayo Clinic time range.")

            % make ts_temp
            ts_temp = ts;
            ts_temp(end+1) = 2*ts_temp(end)-ts_temp(end-1);
            dts = ts_temp(2:end)-ts_temp(1:end-1);
            dts = reshape(dts,1,[]);

            % calculate velocities
            u_z = obj.get_depth_displacements(ts_temp,xs);
            v_z = -(u_z(:,2:end)-u_z(:,1:end-1))./dts;

            % make plot
            imagesc(ts,xs,v_z)
            ylabel('x-position along transducer (m)')
            xlabel('time (s)')
            title("Theoretical Particle Velocities");
            clrbr = colorbar;
            clrbr.Label.String = 'velocity (m/s)';
        end
    end
end






