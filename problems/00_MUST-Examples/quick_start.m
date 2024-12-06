% quick_start.m
%
% In this quick'n easy tutorial, it is shown how to simulate an ultrasound 
% image from the transmit of plane waves. A few scatterers will be insonified 
% with steered planes waves to obtain a compound image. You will use the 
% following fundamental steps:
% 
% A transducer will be chosen with GETPARAM,
% Transmit delays will be designed with TXDELAY
% A pressure field will be calculated with PFIELD
% RF signals will be simulated with the function SIMUS.
% The RF signals will be I/Q demodulated with RF2IQ,
% then beamformed with DAS.
% A compound image will eventually be generated.

%% Define Scatterers
xs = [1.7 1.3 0.7 0 -0.7 -1.3 -1.7 0 -1 1]*1e-2; % in m
zs = [2.8 3.2 3.5 3.6 3.5 3.2 2.8 2 0.8 0.8]*1e-2; % in m
RC = ones(size(xs));

