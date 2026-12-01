load tt_both.mat
graphics_toolkit('gnuplot'); set(0,'defaultfigurevisible','off');
b1 = [37 125 224]/255; b1l = [157 200 247]/255; o1 = [244 114 48]/255; o1l = [250 190 160]/255; k = [0.2 0.2 0.2];
f = figure('position', [0 0 1300 1000]);
M = @(D, x) accumarray(D.ens, x, [], @mean);
P = {{'tL16','xi', '\tau error, Love fundamental, 16 s (s)', 'shallow \xi error (7-60 km)', 'a) \tau vs shallow \xi (2p, 10 ensembles)'}, ...
     {'tL16','vsh','\tau error, Love fundamental, 16 s (s)', 'shallow Vsh error (%, 7-60 km)', 'b) \tau vs shallow Vsh (2p)'}, ...
     {'dl','xi', 'Love fundamental c error at 16 s (%, vs linearized truth)', 'shallow \xi error (7-60 km)', 'c) Love velocity vs shallow \xi: 2p (\tau free) and 2g (\tau fixed)'}, ...
     {'dl','tL16','Love fundamental c error at 16 s (%, vs linearized truth)', '\tau error, Love fundamental, 16 s (s)', 'd) \tau vs Love velocity (2p)'}};
for p = 1:4
  subplot(2,2,p); hold on; box on; grid on; set(gca,'gridcolor',[0.85 0.85 0.85],'fontsize',10);
  x = P{p}{1}; y = P{p}{2};
  if p == 3
    plot(G.(x), G.(y), '.', 'color', o1l, 'markersize', 4);
  end
  plot(A.(x), A.(y), '.', 'color', b1l, 'markersize', 4);
  if p == 3
    mx = M(G, G.(x)); my = M(G, G.(y));
    h2 = plot(mx, my, 's', 'color', o1, 'markerfacecolor', o1, 'markersize', 8);
  end
  mx = M(A, A.(x)); my = M(A, A.(y));
  h1 = plot(mx, my, 'o', 'color', b1, 'markerfacecolor', b1, 'markersize', 8);
  for e = 1:10, text(mx(e), my(e), sprintf('  %d', e), 'fontsize', 9, 'color', k); end
  xl = xlim; yl = ylim; plot(xl, [0 0], '-', 'color', k); plot([0 0], yl, '-', 'color', k); xlim(xl); ylim(yl);
  xlabel(P{p}{3}); ylabel(P{p}{4}); title(P{p}{5});
  if p == 3, legend([h1 h2], {'2p ensemble mean (dots: samples)', '2g ensemble mean'}, 'location', 'northeast'); 
  else, legend(h1, {'ensemble mean (dots: samples)'}, 'location', 'southeast'); end
end
print(f, '-dpng', '-r100', 'tau_tradeoff_line2p10.png');
