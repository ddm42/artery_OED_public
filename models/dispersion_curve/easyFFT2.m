function [A,f_x,f_y] = easyFFT2(a,fs_x,fs_y,M,N)
    %easyFFT Easy-to-use Fast Fourier Transform
    %  Conveniently returns the frequency vector along with the FFT. 
    %
    % +-----------------------------------------------+
    % |                 Matrix (M x N)                |
    % +-----------------------------------------------+
    % |       y1       y2       y3       ...      yN  |
    % +-----------------------------------------------+
    %  x1 |  a11      a12      a13      ...      a1N  |
    %  x2 |  a21      a22      a23      ...      a2N  |
    %  x3 |  a31      a32      a33      ...      a3N  |
    %  ...|  ...      ...      ...      ...      ...  |
    %  xM |  aM1      aM2      aM3      ...      aMN  |
    % +-----------------------------------------------+
    %
    %   a_ij = a(x_i,y_j) <--- row_i, col_j 
    %
    %  Input Arguments
    %   - a_ij             input matrix to be transformed
    %   - fs_x              sampling rate (samples/units_x)
    %   - fs_y              sampling rate (samples/units_y)
    %
    %   Output Arguments
    %   - A_ij          Frequency domain representation 
    %   - f_x           frequency vector (cycles/units_x)
    %   - f_y           frequency vector (cycles/units_y)
%     [M, N] = size(a);
    
    % Compute 2D FFT
    A = fft2(a,M,N);                % Perform 2D FFT
    A = fftshift(A);            % Shift zero frequency to center
    
    % Frequency resolution
    df_x = fs_x / M;                     % Frequency resolution for f_x
    df_y = fs_y / N;                     % Frequency resolution for f_y
    
    % Frequency vectors
    f_x = (-floor(M/2):ceil(M/2-1)) * df_x;    % Frequency vector analagous for x
    f_y = (-floor(N/2):ceil(N/2-1)) * df_y;    % Frequency vector analagous for y

end
