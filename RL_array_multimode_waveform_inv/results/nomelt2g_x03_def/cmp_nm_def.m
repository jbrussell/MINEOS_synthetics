% per-ensemble xi/Vsv band errors for the NoMelt runs (sampling phase, T = 1)
T = load('setup_nomelt2g_x03_def.mat', 'tru', 'zplot'); z = T.zplot(:); b = [7 60; 60 160; 160 250];
for k = 1:3, ib{k} = z >= b(k,1) & z < b(k,2); end
tx = cellfun(@(i) mean(T.tru.xi(i)), ib); tv = cellfun(@(i) mean(T.tru.vsv(i)), ib);
tags = {'nomelt2g_x03_taudj_sx', 'nomelt2g_x03_taudj_sx_jm', 'nomelt2g_x03_def'};
for r = 1:3
  t = tags{r}; txt = fileread(sprintf('results/%s/figures/summary.txt', t));
  Lt = str2double(regexp(txt, 'true model ([0-9.]+)', 'tokens', 'once')); R = [];
  for e = 1:10
    f = sprintf('results/%s/step2/chain_%s_%02d.mat', t, t, e); if ~exist(f, 'file'), continue; end
    s = load(f); L = s.sv.L; nb = numel(L) - size(s.sv.xi, 2)*5; xm = mean(s.sv.xi, 2); vm = mean(s.sv.vsv, 2);
    R(end+1, :) = [Lt - median(L(nb+1:end)), cellfun(@(i) mean(xm(i)), ib) - tx, cellfun(@(i) mean(vm(i)), ib) - tv];
  end
  for n = unique([4 size(R, 1)])
    Q = R(1:n, :);
    printf('%-26s %2d ens: gap %5.0f-%5.0f | xi sh %+.3f dp %+.3f |err| %.3f | vsv sh %+.3f dp %+.3f |err| %.3f\n', t, n, min(Q(:,1)), max(Q(:,1)), ...
      mean(Q(:,2)), mean(Q(:,4)), mean(mean(abs(Q(:,2:4)))), mean(Q(:,5)), mean(Q(:,7)), mean(mean(abs(Q(:,5:7)))));
  end
end
