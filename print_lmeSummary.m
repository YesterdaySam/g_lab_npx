function [lme_sum] = print_lmeSummary(lme)

% Apply Bonferroni conservative correction, with max of 1
p_corr = min(lme.Coefficients.pValue * numel(lme.Coefficients.pValue),1);

lme_sum = [lme.Coefficients.tStat p_corr lme.Coefficients.pValue lme.Coefficients.Estimate lme.Coefficients.DF];
writematrix(lme_sum, 'temp.txt', 'Delimiter', 'tab');
clipboard('copy',fileread('temp.txt'))
end