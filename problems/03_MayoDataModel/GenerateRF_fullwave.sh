#!/bin/bash

nohup /opt/MATLAB/R2023b/bin/matlab -nodisplay -nosplash -nodesktop -r "try, run('/home/ddm42/artery_OED/problems/03_MayoDataModel/GenerateRF_fullwave.m'); catch ME, disp(ME.message); end; exit;" > /home/ddm42/artery_OED/problems/03_MayoDataModel/out.txt 2>&1 &
