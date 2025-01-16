function [loss_f,loss_g,loss_h] = ErrNormFrobSquared(data,F,F_m,F_mm)
% This function calculates the loss term and its gradient,hessian wrt/ m.
%
% Context: this function is used as a function handle in solving an
% estimation problem as part of an OED problem. It can be passed as
% "err_norm_fcn" in solveToyProblem.m
%
% Term: (1/2)*||F(m)-d||^2 = (1/2)*(F(m)-d)_i(F(m)-d)_i
loss_f = 0.5*norm(F-data,"fro")^2;

% Gradient: (F(m)-d)_i(F'(m))_i
loss_g = sum((F-data).*F_m,"all");

% Hessian: (F'(m))_i(F'(m))_i + (F(m)-d)_i(F''(m))_i
loss_h = sum(F_m.*F_m + (F-data).*F_mm,"all");

end