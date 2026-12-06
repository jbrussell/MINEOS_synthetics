runs = {'line2g_x03_taudj_sx','line2g_x03_taudj_sxstrong','line2g_x03_taudj_sxweak','line2g_x03_taudj_sx_noxp','line2g_x03_taudj_sx_truestart','line2g_x03_taudj_sx_blk'};
lab  = {'sx','sxstrong','sxweak','noxp','truestart','blk'};
bands = [7 60; 60 160; 160 250];  tru = [1.077 1.064 1.001];
R = [];  % run, ens, medL, xi1, xi2, xi3, sigL, sigR, vsv_mean_err?
for r = 1:numel(runs)
  for e = 1:10
    f = sprintf('results/%s/step2/chain_%s_%02d.mat', runs{r}, runs{r}, e);
    if ~exist(f, 'file'), continue; end
    s = load(f); P = load(sprintf('results/%s/figures/posterior_summary_%s.mat', runs{r}, runs{r})); z = P.P.z(:);
    L = s.sv.L; nb = numel(L) - size(s.sv.xi, 2)*5;  % sampling part: last ns*thin iterations
    medL = median(L(nb+1:end));
    xm = mean(s.sv.xi, 2); b = zeros(1,3);
    for k = 1:3, ii = z >= bands(k,1) & z < bands(k,2); b(k) = mean(xm(ii)); end
    sg = median(s.sv.sig, 1);
    R(end+1,:) = [r e medL b sg(1) sg(3)];
  end
end
save('-ascii', 'ridge_check.txt', 'R');
printf('%-10s %3s %8s  %6s %6s %6s  %6s %6s %6s\n', 'run','ens','medlogL','xi7-60','60-160','160-250','|err|','sigL','sigR');
for i = 1:size(R,1)
  printf('%-10s %3d %8.0f  %6.3f %6.3f %6.3f  %6.3f %6.2f %6.2f\n', lab{R(i,1)}, R(i,2), R(i,3), R(i,4:6), mean(abs(R(i,4:6)-tru)), R(i,7), R(i,8));
end
err = mean(abs(R(:,4:6) - tru), 2); sh = R(:,4) - tru(1); dp = R(:,6) - tru(3);
nt = R(:,1) ~= 5;   % exclude truestart
c = corr([R(nt,3) err(nt) sh(nt) dp(nt)]);
printf('\nacross the 40 non-oracle ensembles: corr(logL, mean|xi err|) = %.2f, corr(logL, shallow err) = %.2f, corr(logL, deep err) = %.2f, corr(shallow err, deep err) = %.2f\n', c(1,2), c(1,3), c(1,4), c(3,4));
for r = 1:6, ii = R(:,1)==r; [~,j] = max(R(ii,3)); q = find(ii); q = q(j);
  printf('%-10s best-fit ensemble %d: logL %.0f, xi bands %s, |err| %.3f; ensemble mean |err| %.3f\n', lab{r}, R(q,2), R(q,3), mat2str(R(q,4:6),4), err(q), mean(err(ii))); end
