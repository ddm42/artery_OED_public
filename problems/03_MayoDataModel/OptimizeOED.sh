#!/bin/bash

nohup /opt/MATLAB/R2023b/bin/matlab -nodisplay -nosplash -nodesktop -r "try, run('/home/ddm42/artery_OED/problems/03_MayoDataModel/OptimizeOED.m'); catch ME, disp(ME.message); end; exit;" > /home/ddm42/artery_OED/problems/03_MayoDataModel/progress_log_OptimizeOED.txt 2>&1 &
