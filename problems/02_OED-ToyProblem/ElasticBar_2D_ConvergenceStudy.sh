#!/bin/bash

/mnt/opt/MATLAB/R2019b/bin/matlab -nodisplay -nosplash -nodesktop -r "try, run('/home/ddm42/artery_OED/problems/02_OED-ToyProblem/ElasticBar_2D_ConvergenceStudy.m'); catch ME, disp(ME.message); end; exit;" | tee -a /home/ddm42/artery_OED/problems/02_OED-ToyProblem/out.txt
