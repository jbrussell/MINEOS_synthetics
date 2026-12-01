W='/tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv'; S='/tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad'; cd(W); addpath('../run_MINEOS/shims'); addpath('functions');
graphics_toolkit('gnuplot'); set(0,'defaultfigurevisible','off');
U=load('setup_line2p10.mat'); P0=load(U.opt.prepfile); P0=P0.P; u=load('refupd_line2p10.mat'); u=u.U; Pu=load(u.prepfile); Pu=Pu.P;
[~,cfg]=apply_reference(U.rec,U.cfg,Pu,U.Tdisp,U.fb); L=cfg.lin; z=L.z(:); T=U.Tdisp(:);
zz=(0:1:350)'; vt=card_at_depth(P0.card_true,'vsh',zz+cfg.zw)/1000; vv=card_at_depth(P0.card_true,'vsv',zz+cfg.zw)/1000;
cent=zeros(numel(T),2); sh=cent;
for n=1:2, for k=1:numel(T), K=L.KL{n}.vsh(k,:)'; cent(k,n)=sum(K.*z)/sum(K); sh(k,n)=sum(K(z<60))/sum(K); end; end
fprintf('T     %s\n', mat2str(T',3)); fprintf('c0 true %s\nc1 true %s\n', mat2str(U.CtrueL(:,1)',4), mat2str(U.CtrueL(:,2)',4));
fprintf('c1-c0 %s\n', mat2str((U.CtrueL(:,2)-U.CtrueL(:,1))',2));
fprintf('K_vsh centroid depth b0 %s\n                     b1 %s\nfraction above 60 km b0 %s\n                     b1 %s\n', mat2str(cent(:,1)',3), mat2str(cent(:,2)',3), mat2str(sh(:,1)',2), mat2str(sh(:,2)',2));
b1=[37 125 224]/255; o1=[244 114 48]/255; g=[0.45 0.45 0.45];
f=figure('position',[0 0 1400 650]);
subplot(1,4,1); plot(vt,zz,'-','color',b1,'linewidth',2); hold on; plot(vv,zz,'-','color',o1,'linewidth',2); set(gca,'ydir','reverse'); ylim([0 300]); grid on; box on;
xlabel('velocity (km/s)'); ylabel('depth below seafloor (km)'); title('a) true model'); legend({'Vsh','Vsv'},'location','southwest');
ks=[1 2 4 6]; tt={'b) Love branch 0 (labelled fundamental)','c) Love branch 1 (first overtone)'};
cc=[b1;o1]; ls={'-','--',':','-.'};
for n=1:2
  subplot(1,4,1+n); hold on; grid on; box on;
  for j=1:numel(ks), K=L.KL{n}.vsh(ks(j),:)'; dz=abs(gradient(z)); plot(K./dz,z,ls{j},'color',cc(n,:),'linewidth',2); end
  set(gca,'ydir','reverse'); ylim([0 300]); xlabel('dc/dVsh per km'); title(tt{n});
  legend(arrayfun(@(k) sprintf('%.0f s',T(k)),ks,'uniformoutput',false),'location','southeast');
end
subplot(1,4,4); hold on; grid on; box on;
plot(T,U.CtrueL(:,1),'-o','color',b1,'linewidth',2,'markerfacecolor',b1); plot(T,U.CtrueL(:,2),'-s','color',o1,'linewidth',2,'markerfacecolor',o1);
set(gca,'xscale','log'); xlim([15 180]); xlabel('period (s)'); ylabel('true phase velocity (km/s)'); title('d) Love branches 0 and 1'); legend({'branch 0','branch 1'},'location','northwest');
print(f,'-dpng','-r100',fullfile(S,'love_kernels_line2p10.png'));
