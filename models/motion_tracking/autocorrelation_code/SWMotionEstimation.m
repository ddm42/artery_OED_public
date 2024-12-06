% Verasonics Data Analysis
% Matthew W. Urban
% 06/23/10

clear all;close all;clc;warning off;

tic;

%% Loading data
% filename0 = ['151456'; 
%     '152256'; 
%     '152503'; 
%     '152631'; 
%     '153721'; 
%     '154021'; 
%     '154248'; 
%     '154413'; ];
filename0 = '151456';
data_dir = 'C://Users/defen/Dropbox/IQData_US_VelocityEstimation_Autocorrelation/';

% Parameters
c = 1540;
fdem = 5e6; % 5 MHz
Tprf = 3*95e-6;
fprf = 1/Tprf; % frame rate (pulse repetition frequency) and the pulse repetition period is Tprf.
TemporalFilter = 0;
SpatialMedianFilter = 1;

for nn1 = 1:length(filename0)
    clc;[nn1 length(filename0)]
    filename = [data_dir,'IQDataSW20240202T',num2str(filename0(nn1,:)),'.mat'];
    load(filename)
    IQ = IQDataS(1:330,:,2:end);
    Bmode = abs(IQ(:,:,10));
    clear IQDataS;
    
    [NS,NL,Ne] = size(IQ);
    
    %% Motion calculation
    % 1D autocorrelation with spatial and temporal averaging
    Twin = 2;
    Zwin = 3;
    MedFiltFlag = 1;
    %vm is all the velocities at all the depth windows at all the time windows
    vm = Autocorrelation1DZhao(IQ,c,fprf,fdem,Twin,Zwin,MedFiltFlag);
    % vm = Autocorrelation1DZhaoPKijanka(IQ,c,fprf,fdem,Twin,Zwin,MedFiltFlag); % Optimized version
%     t = Tprf:Tprf:Tprf*(size(vm,3));
    
    [NS,NL,Ne] = size(vm);
    
    if SpatialMedianFilter == 1 % depth direction (and between pulses)
        for n1 = 1:Ne
            vm(:,:,n1) = medfilt2(vm(:,:,n1),[3 3]);
        end
    end
    
    if TemporalFilter == 1 % long time direction (velocity vs. time)
        [bf,af] = butter(3,[50/(fprf/2) 950/(fprf/2)]);
        for n1 = 1:NS
            for n2 = 1:NL
                vm(n1,n2,:) = filtfilt(bf,af,vm(n1,n2,:));
            end
        end
    end
    
    %% Plotting parameters
    lambda = c/fdem;
    dx = 0.5*lambda;
    dz = 0.5*lambda;
    x = 0:dx:dx*(NL-1);
    z = dz:dz:dz*size(vm,1);
    
    save([filename(1:end-4),'_Results1.mat'],'c','fprf','Tprf','lambda','dx','dz','x','z','vm','Bmode');
end

toc;