function [loss_f,loss_g,loss_h] = ErrNormL2Squared(data,F,F_m,F_mm)
% This function calculates the loss term and its gradient,hessian wrt/ m.
%
% Context: this function is used as a function handle in solving an
% estimation problem as part of an OED problem. It can be passed as
% "err_norm_fcn" in solveToyProblem.m
%
% Note: F must be a VECTOR. This error-norm function does not work with the
% matrix particle velocity data.
%
% Note: This function can handle "m" being a vector.
%
assert(iscolumn(F))
assert(iscolumn(data))

% Note: F(m) = F_l <-- objective function index is l
% Term: (1/2)*||F(m)-d||^2 = (1/2)*(F(m)-d)_l(F(m)-d)_l
loss_f = 0.5*norm(F-data)^2;

% Gradient: (F(m)-d)_l(F'(m))_li
loss_g = transpose(sum((F-data).*F_m,1));

% Hessian: (F'(m))_il(F'(m))_lj + (F(m)-d)_l(F''(m))_lij
loss_h = F_m'*F_m + sum((F-data).*F_mm,1);

end