function [f,g,h] = calculate_estimation_loss_fgh(err_norm_fcn,regularization_fcn,theoretical_model,data,m)
% This function calculates the loss function for an estimation problem by
% combining a theoretical model, data, a norm of the error, and regularization on
% the estimated variable m.

[F,F_m,F_mm] = theoretical_model.solve4estimation(m);
[loss_f,loss_g,loss_h] = err_norm_fcn(data,F,F_m,F_mm);
[reg_f,reg_g,reg_h] = regularization_fcn(m);
f = loss_f + reg_f;
g = loss_g + reg_g;
h = loss_h + reg_h;

end