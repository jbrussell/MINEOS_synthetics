R = load('ridge_check.txt'); tru = [1.077 1.064 1.001];
lab = {'sx (9e-5)','sxstrong (4.5e-5)','sxweak (1.8e-4)','noxp (\xi\rightarrow1 prior off)','truestart (oracle)','blk (block moves)'};
mk = {'o','s','^','d','p','v'}; col = [0 0.45 0.74; 0.85 0.33 0.10; 0.93 0.69 0.13; 0.49 0.18 0.56; 0.2 0.6 0.2; 0.9 0.2 0.5];
figure('visible','off','position',[0 0 1200 480]);
subplot(1,2,1); hold on;
for r = 1:6, ii = R(:,1)==r; plot(R(ii,4)-tru(1), R(ii,6)-tru(3), mk{r}, 'color', col(r,:), 'markerfacecolor', col(r,:), 'markersize', 7); end
plot(0, 0, 'k+', 'markersize', 14, 'linewidth', 2); grid on;
xlabel('\xi error, 7-60 km (ensemble mean - true)'); ylabel('\xi error, 160-250 km (ensemble mean - true)');
title('Shallow vs deep \xi error per ensemble (r = -0.81, 50 non-oracle ensembles)'); legend([lab {'truth'}], 'location', 'northeast');
subplot(1,2,2); hold on; err = mean(abs(R(:,4:6)-tru), 2);
for r = 1:6, ii = R(:,1)==r; plot(R(ii,3), err(ii), mk{r}, 'color', col(r,:), 'markerfacecolor', col(r,:), 'markersize', 7); end
grid on; xlabel('median log L of the T = 1 chain (sampling phase)'); ylabel('mean |\xi band error| (3 bands, 7-250 km)');
title('Fit vs \xi error per ensemble (r = -0.14, 50 non-oracle ensembles)');
print('-dpng', '-r110', 'ridge_check_blk.png');
