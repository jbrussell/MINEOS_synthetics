cd('/tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv'); addpath('../run_MINEOS/shims'); addpath('functions'); addpath('../run_MINEOS/functions'); U=load('setup_line2p10.mat','opt'); o=U.opt;
load('/tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/kern_short.mat'); C=read_model_card(fullfile(o.mdir,'CARDS',[o.trueid '.card']));
graphics_toolkit('gnuplot'); set(0,'defaultfigurevisible','off');
zw=5; T=out.periods(:)';
for b=1:2
  K=out.K{b}; K.vsh(~isfinite(K.vsh))=0; r=K.rad(:); [ru,iu]=unique(C.rad(:),'last');
  Cv=C.vsh(:); V=interp1(ru,Cv(iu),r,'nearest','extrap'); z=(6371000-r)/1000-zw; dr=abs(gradient(r));
  for k=1:numel(T)
    rel=K.vsh(:,k).*V/out.phv(k,b);            % (dc/c)/(dV/V) per m
    R{b}(:,k)=rel*1000; F=rel.*dr; tot=sum(F);
    bins=[0 7;7 30;30 60;60 100;100 200;200 2000];
    for q=1:6, ii=z>=bins(q,1)&z<bins(q,2); fr(q)=sum(F(ii))/tot; end
    fprintf('branch %d T %5.1f c %.3f: sum rel %.2f | crust 0-7 %.2f  7-30 %.2f  30-60 %.2f  60-100 %.2f  100-200 %.2f  >200 %.2f | centroid %.0f km\n', b-1, T(k), out.phv(k,b), tot, fr, sum(F.*z)/tot);
  end
  Z{b}=z;
end
b1=[37 125 224]/255; o1=[244 114 48]/255; a1=[0 184 148]/255; y1=[242 166 0]/255;
f=figure('position',[0 0 1400 700]);
zz=(0:0.5:200)'; ii=numel(C.rad):-1:1; zc=(6371000-C.rad)/1000-zw; m=zc>=-5&zc<=200;
subplot(1,3,1); plot(C.vsh(m)/1000,zc(m),'-','color',b1,'linewidth',2); hold on; plot(C.vsv(m)/1000,zc(m),'-','color',o1,'linewidth',2);
set(gca,'ydir','reverse'); ylim([0 200]); xlim([0 5]); grid on; box on; xlabel('km/s'); ylabel('depth below seafloor (km)'); title('a) true model'); legend({'Vsh','Vsv'},'location','southwest');
plot([0 5],[7 7],'k--'); text(0.2,10,'Moho (inversion starts here; crust fixed)','fontsize',8);

subplot(1,3,2); hold on; grid on; box on; h=[]; lab={};
for j=1:4, k=j; h(end+1)=plot(R{1}(:,k),Z{1},'-','color',b1*(1-0.2*(j-1))+[1 1 1]*0.2*(j-1),'linewidth',2); lab{end+1}=sprintf('branch 0, %.0f s',T(k)); end
set(gca,'ydir','reverse'); ylim([0 60]); xlabel('(dc/c)/(dVsh/Vsh) per km'); title('b) Love branch 0 at 5-8 s (0-60 km)'); legend(h,lab,'location','southeast');
plot(xlim,[7 7],'k--');
subplot(1,3,3); hold on; grid on; box on; h=[]; lab={};
nz=@(x) x/max(abs(x));
k16=find(abs(T-16)<0.5); k20=find(abs(T-20)<0.5); k31=find(abs(T-31)<0.5);
h(end+1)=plot(nz(R{1}(:,1)),Z{1},'-','color',b1,'linewidth',2); lab{end+1}='branch 0, 5 s (ambient noise)';
h(end+1)=plot(nz(R{1}(:,3)),Z{1},'--','color',b1,'linewidth',2); lab{end+1}='branch 0, 7 s (ambient noise)';
h(end+1)=plot(nz(R{2}(:,k16)),Z{2},'-','color',a1,'linewidth',2); lab{end+1}='branch 1, 16 s (lid wave)';
h(end+1)=plot(nz(R{2}(:,k20)),Z{2},'--','color',a1,'linewidth',2); lab{end+1}='branch 1, 20 s (lid wave)';
h(end+1)=plot(nz(R{1}(:,k16)),Z{1},'-','color',o1,'linewidth',2); lab{end+1}='branch 0, 16 s (LVZ wave)';
set(gca,'ydir','reverse'); ylim([0 200]); xlim([-0.4 1.05]); xlabel('kernel / its peak'); title('c) shapes: 5-7 s vs 16-20 s'); legend(h,lab,'location','southeast');
plot(xlim,[7 7],'k--');
print(f,'-dpng','-r100','/tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/love_kernels_short.png');
