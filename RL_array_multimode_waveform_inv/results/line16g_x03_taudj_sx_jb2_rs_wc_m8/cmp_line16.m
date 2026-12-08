% per-ensemble band means of the ensemble-mean xi and Vsv profiles minus truth: 4- vs 16-branch data
T = load('setup_line2g_x03_taudj_sx_jb2_rs_wc.mat', 'tru', 'zplot'); z = T.zplot(:);
b = [7 60; 60 160; 160 250; 250 350]; ib = arrayfun(@(k) z >= b(k,1) & z < b(k,2), 1:4, 'uni', 0);
tx = cellfun(@(i) mean(T.tru.xi(i)), ib); tv = cellfun(@(i) mean(T.tru.vsv(i)), ib); th = cellfun(@(i) mean(T.tru.vsh(i)), ib);
for t = {'line2g_x03_taudj_sx_jb2_rs_wc', 'line16g_x03_taudj_sx_jb2_rs_wc', 'line16g_x03_taudj_sx_jb2_rs_wc_m8'}
  t = t{1}; X = []; V = []; H = [];
  for e = 1:4
    s = load(sprintf('results/%s/step2/chain_%s_%02d.mat', t, t, e));
    xm = mean(s.sv.xi, 2); vm = mean(s.sv.vsv, 2); hm = mean(s.sv.vsh, 2);
    X(e,:) = cellfun(@(i) mean(xm(i)), ib) - tx; V(e,:) = cellfun(@(i) mean(vm(i)), ib) - tv; H(e,:) = cellfun(@(i) mean(hm(i)), ib) - th;
  end
  printf('%s (bands 7-60 / 60-160 / 160-250 / 250-350 km; mean over 4 ensembles [min..max])\n', t);
  for q = {{'xi ', X}, {'Vsv', V}, {'Vsh', H}}
    M = q{1}{2}; printf('  %s err %s   range of ensembles %s..%s   mean |err| %.3f\n', q{1}{1}, mat2str(mean(M), 2), mat2str(min(M), 2), mat2str(max(M), 2), mean(abs(M(:))));
  end
end
