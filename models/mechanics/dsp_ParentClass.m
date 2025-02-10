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

classdef (Abstract) dsp_ParentClass
    % outputs z-displacement(depth) in the shape of a spherical wave that
    % begins at Xc and propagates outward
    methods (Abstract)
        displace(obj,X,t)
    end
    methods
        function obj = dsp_ParentClass()
        end
        function visualize_time(obj,X,t,varargin)
            narginchk(3,4)
            switch nargin
                case 3
                    delay = 0.5; % seconds
                case 4
                    delay = varargin{1};
            end

            for i = 1:length(t)
                u = obj.displace(X,t(i));
                x = X + u;

                scatter(x(:,1),x(:,3));
                set(gca, 'YDir', 'reverse')
                xlabel('x-position along transducer (m)')
                ylabel('z-depth from transducer (m)')
                title(sprintf('scatter positions: time=%.2e',t(i)));
                pause(delay);
            end
        end
        function visualize_video(obj, X, t)
            % Define the filename and create a VideoWriter object
            filename = 'visualization.mp4';
            v = VideoWriter(filename, 'MPEG-4');
            v.FrameRate = 8; % Set the desired frame rate (frames per second)
            open(v);
            % Loop through each time step
            for i = 1:length(t)
                u = obj.displace(X,t(i));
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