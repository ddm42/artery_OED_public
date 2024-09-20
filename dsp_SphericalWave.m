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

classdef dsp_SphericalWave
    % outputs z-displacement(depth) in the shape of a spherical wave that
    % begins at Xc and propagates outward
    properties
        f (1,1) {mustBePositive} = 1
        k (1,1) {mustBePositive} = 1
        Xc (1,3) {mustBeNumeric} = [0 0 0]
        Xa (1,1) {mustBeNumeric} = 1
    end
    methods
        function obj = dsp_SphericalWave(f,k,Xc,Xa)
            obj.f = f;
            obj.k = k;
            obj.Xc = Xc;
            obj.Xa = Xa;
        end
        function u = displace(obj,X,t)
            u = zeros(size(X,1),3);
            thetas = 2*pi*obj.f*t - obj.k*vecnorm(X - obj.Xc, 2, 2);
%             thetas = max(thetas, 0);
            u(:,3) = obj.Xa*sin(thetas);
        end
        function visualize(obj,X)
            u = zeros(size(X,1),3);
            distances = vecnorm(X - obj.Xc, 2, 2);
            N_t = 100;
            t = linspace(0,10/obj.f,N_t);
            for i = 1:N_t
                thetas = 2*pi*obj.f*t(i) - obj.k*distances;
                thetas = max(thetas, 0);
                u(:,3) = obj.Xa*sin(thetas);
                x = X + u;

                scatter(x(:,1),x(:,3),'.');
                set(gca, 'YDir', 'reverse')
                xlabel('x-position along transducer (m)')
                ylabel('z-depth from transducer (m)')
                title(sprintf('time=%.2e',t(i)));
                pause(0.5);
            end
        end
        function visualize_time(obj,X,t)
            u = zeros(size(X,1),3);
            distances = vecnorm(X - obj.Xc, 2, 2);
            for i = 1:size(t,2)
                thetas = 2*pi*obj.f*t(i) - obj.k*distances;
                thetas = max(thetas, 0);
                u(:,3) = obj.Xa*sin(thetas);
                x = X + u;

                scatter(x(:,1),x(:,3));
                set(gca, 'YDir', 'reverse')
                xlabel('x-position along transducer (m)')
                ylabel('z-depth from transducer (m)')
                title(sprintf('time=%.2e',t(i)));
                pause(0.5);
            end
        end
        function visualize_video(obj, X, t)
            % Initialize displacement vector
            u = zeros(size(X,1), 3);
            % Calculate distances from the center
            distances = vecnorm(X - obj.Xc, 2, 2);
            % Define the filename and create a VideoWriter object
            filename = 'visualization.mp4';
            v = VideoWriter(filename, 'MPEG-4');
            v.FrameRate = 8; % Set the desired frame rate (frames per second)
            open(v);
            % Loop through each time step
            for i = 1:length(t)
                % Calculate phase angles
                thetas = 2 * pi * obj.f * t(i) - obj.k * distances;
%                 thetas = max(thetas, 0);
                % Update displacement in the z-direction
                u(:,3) = obj.Xa * sin(thetas);
                % Update positions
                x = X + u;
                % Create scatter plot
                scatter(x(:,1), x(:,3));
                set(gca, 'YDir', 'reverse');
                xlabel('x-position along transducer (m)');
                ylabel('z-depth from transducer (m)');
                title(sprintf('time=%.2e', t(i)));
                drawnow;
                % Capture the current frame
                frame = getframe(gcf);
                % Write the frame to the video
                writeVideo(v, frame);
            end
            % Close the VideoWriter object
            close(v);
        end
    end
end