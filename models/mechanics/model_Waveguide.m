% model_cls
%
% model class - defines solve function
%       can also store different types of data
%
% defines a method "solve"
%   input:  input - generic input argument (ideally receives one argument)
%   output: output - generic output argument (ideally returns one output)
% 

classdef model_Waveguide < model_Mechanics
    % mechanics model that outputs a dsp_fcn object (subclass of
    % dsp_ParentClass) that can displace scatterers based on motion data 
    % from the SAFE model. 
    properties
        dx % [m]
        dt % [s]
        xMax % [m]
        tMax % [s]
    end
    properties (Dependent)
        xs % [m] - vector of x-coordinates corresponding to rows of V.
            % keep the dx between rows the same, but you can
            % use this variable to shift where the transducer is relative
            % to the Field II ROI.
        ts % [s] - vector of time values corresponding to columns of V
        xtGrid 
    end
    methods
        function obj = model_MayoData(dx,dt,xMax,tMax)
            % define xtgrid
            obj.dx = dx;
            obj.dt = dt;
            obj.xMax = xMax;
            obj.tMax = tMax;
        end
        function xs = get.xs(obj)
            xs = 0:obj.dx:obj.xMax; % copied from FullWaveSimulation.m
        end
        function ts = get.ts(obj)
            ts = 0:obj.dt:obj.tMax; % copied from FullWaveSimulation.m
        end
        function xtGrid = get.xtGrid(obj)
            xtGrid.dx = obj.dx;
            xtGrid.dt = obj.dt;
            xtGrid.xMax = obj.xMax;
            xtGrid.tMax = obj.tMax;
        end
    end
    methods (Access=protected)
        function obj = doSolve(obj,data_in)
            % input check
            assert(isfield(data_in,'elasVal'))
            assert(isfield(data_in,'viscVal'))
            assert(isfield(data_in,'SolidRadius'))
            assert(isfield(data_in,'SolidThickness'))

            % define circumferential order (Fourier series)
            descritization.highestCircumferentialOrder = 8;

            % define tube (cross section)
            tube.SolidRadius = 0.0060;
            tube.SolidThickness = 0.0010;
            tube.OutsideTissueThickness = 0.000; % used for making two solid layers of different material properties

            % define material
                % Voigt: G0(1+1i*tau*omega) or G0(1+tau*d/dt)
                % tau = eta/G0, where eta=viscosity
            material.wallDensity = 1000;
            material.veModel = "Voigt"; %"Fractional-Voigt" or "Voigt" or "Standard-Solid"
            assert(data_in.elasVal~=0)
            material.Solid.tau = data_in.viscVal/data_in.elasVal;
            material.Solid.G0 = data_in.elasVal;
            material.OutsideTissue.tau = 0.05e-3;
            material.OutsideTissue.G0 = 40e+3;

            % compute response
            approach = "Time-Domain"; %"Time-Domain" or "Frequency-Domain"
            response = FullWaveSimulation(tube,material,descritization,obj.xtGrid,approach);

            % extract velocity matrix
            V = response.v';
            [Nx,Nt] = size(V);

            % calculate dts vector
            ts_temp = response.t;
            ts_temp(end+1) = 2*ts_temp(end)-ts_temp(end-1);
            dts = ts_temp(2:end)-ts_temp(1:end-1);
            dts = reshape(dts,1,[]);

            % integrate V(x,t) over time to find U(x,t)
            U = zeros(Nx,Nt+1);
            for i = 1:Nt
                U(:,i+1) = U(:,i) + V(:,i)*dts(i);
            end

            % output a displacement function
            obj.data_out.dsp_fcn = dsp_MayoData(response.x,ts_temp,U);
        end
    end
    methods (Access=public)
        function [F,F_m,F_mm] = solve4estimation(obj,m)
            % Ask the dsp_fcn which fieldName is the material property
            % (estimation problem variable)
            matPropName = obj.dsp_fcn.estimationFieldName;
            obj.dsp_fcn.(matPropName) = m;
            
            % get the function values for every pixel at every time step
            % (to match the experimental data's shape)
            F = obj.dsp_fcn.compute_v(obj.X,obj.Z,obj.ts);
            F_m = obj.dsp_fcn.compute_v_m(obj.X,obj.Z,obj.ts);
            F_mm = obj.dsp_fcn.compute_v_mm(obj.X,obj.Z,obj.ts);

        end
    end
end