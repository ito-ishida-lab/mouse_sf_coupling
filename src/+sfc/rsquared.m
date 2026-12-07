function r2 = rsquared(x,y)
% coefficient of determination
mdl = fitlm(x,y);
r2 = mdl.Rsquared.Adjusted;

end