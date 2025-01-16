function [reg_f,reg_g,reg_h] = RegNone(m)
% This function calculates the regularization term and its gradient,hessian wrt/ m.
%
% Context: this function is used as a function handle in solving an
% estimation problem as part of an OED problem. It can be passed as
% "regularizatiom_fcn" in solveToyProblem.m
%
% Term: 0, represents having no regularization.
reg_f = 0;
reg_g = 0;
reg_h = 0;
end