% Daniel Michael - field II
% 
% simple_problem_1

% Description of some functions
% 
% The following functions useful for the lab are part of the Field II simulator (full reference manual is at https://field-ii.dk/documents/users_guide.pdf).
% 
% 
% field_init;
% 
% - start and initiation of the  Field II environment. You have to do this one time before starting working with the simulator.
% 
% 
% field_end;
% 
% - end of the simulator, freeing of allocated memory, etc. Do this after you finis working with the siumlator.
% 
% 
% set_sampling (fs);
% 
% input:
% - setting of the sampling frequency. The data will be simulated with this sampling frequency ( in Hz).
% 
% 
% Th = xdc_linear_array (no_elements, width, height, kerf, no_sub_x, no_sub_y, focus);
% 
% - creating acoustic transducer consisting of a linear array of piezoelectric elements
% 
% input:
% no_elements - number of physical elements
% width [m] - šwidth of the element (in x)
% height [m] - height of the element (in y)
% kerf [m] - distance in x between the elements
% no_sub_x - number of subdivisions in x
% no_sub_y - number of subdivisions in y
% focus[] [m] - fixed focus for array [x,y,z]
% 
% output:
% Th - variable with the information about the transducer
% 
% 
% xdc_excitation (Th, pulse);
% 
% - setting an ecitation pulse for a transducer Th
% 
% input:
% Th –- variable with the information about the transducer
% pulse -– excitation signal
% 
% 
% xdc_impulse(Th,pulse);
% 
% - assigning an impulse response to a transducer
% 
% input:
% Th - variable with the information about the transducer
% pulse - impuse response
% 
% 
% [hp, start_time] = calc_hp(Th, points)
% 
% - computation of the acoustic field
% 
% input:
% Th - variable with the information about the transducer
% points - [x1, y1, z1; x2, y2, z2; …, xn, yn, zn] – coordinates of the points where the acoustic field is measured - one row is one point in space, tj. bodù, ve kterých se urèují èasové promìnné hodnoty tlaku. Každý øadek odpovídá jednomu bodu.
% 
% output:
% hp – - acoustic field, alongside first dimension is the time, alongside the second dimension are the indices of the points
% start_time -– timestamp of the first point
% 
% - apodization
% 
% xdc_apodization(Th,times,values);
% 
% input:
% Th - variable with the information about the transducer
% times - times at which the apodization changes
% values - apodization weights for each element

path(path,'.\m_files');
field_init

% Set field properties (not considered for calc_scat_all or
% calc_scat_multi)
set_field ('c',1540);
set_field ('att',1.5*100);
set_field ('Freq_att',0.5*100/1e6);
set_field ('att_f0',3e6);
set_field ('use_att',1);

% Define the transducer
R=8/1000; % Radius of transducer
Rfocal=20/1000; % Focal radius of transducer
ele_size=1/1000; % Size of mathematical elements
Th = xdc_concave (R, Rfocal, ele_size);




% Terminates the program
field_end