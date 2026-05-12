
clear all
clc
close all



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% load G00_11.mat
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

syms N1 N2t N2 N3t N3 V x xm 
% alpha1 alpha2t alpha2 alpha3t alpha3 beta_m beta_r beta_f s1 s2t s2 s3t s3 r1 r2 f2t f3 m1 m2 m3t m3 k_p k_w teta_w a0 aT gamma tau delta r_V p_V c_V Delta_C V_C Delta_S V_S CATCH_excess 

sis=@sistema;

alpha1=1;
alpha2t=1;
alpha2=1;
alpha3t=1;
alpha3=1;


beta_m=1;
beta_r=1; 
beta_f=1;

s1=0.3;
s2t=0.6;
s2=0.6;
s3t=0.9;
s3=0.9;

r1=1;
r2=0.8;
f2t=0.8;
f3=1;
m1=0.4;
m2=0.3;
m3t=0.2;
m3=0.2;

k_p=2000000;
k_w=0.01;
teta_w=3;

p_V=100000;
c_V=100;
Delta_C=-1;
V_C=0.05;
V0=0.3;
a0=1;
V_S=1;
delta=1;


syms r_V;
gamma=0;
aT=0;
tau=0;
Delta_S=0;
CATCH_excess=0;






r2t=r2*(1-beta_r*x);
f3t=f3*(1-beta_f*x);
m2t=m2*(1+beta_m*x);

price = @(w) k_p*w;
weight = @(s) k_w*s^teta_w;


den_h=alpha1*(price(weight(s1))*weight(s1)*N1)^gamma+alpha2t*(price(weight(s2t))*weight(s2t)*N2t)^gamma+alpha2*(price(weight(s2))*weight(s2)*N2)^gamma+alpha3t*(price(weight(s3t))*weight(s3t)*N3t)^gamma+alpha3*(price(weight(s3))*weight(s3)*N3)^gamma;
h1=alpha1*(price(weight(s1))*weight(s1)*N1)^gamma/den_h;
h2t=alpha2t*(price(weight(s2t))*weight(s2t)*N2t)^gamma/den_h;
h2=alpha2*(price(weight(s2))*weight(s2)*N2)^gamma/den_h;
h3t=alpha3t*(price(weight(s3t))*weight(s3t)*N3t)^gamma/den_h;
h3=alpha3*(price(weight(s3))*weight(s3)*N3)^gamma/den_h;

F=(a0+aT)*V/(1+h1*(a0+aT)*tau*N1+h2t*(a0+aT)*tau*N2t+h2*(a0+aT)*tau*N2+h3t*(a0+aT)*tau*N3t+h3*(a0+aT)*tau*N3+Delta_S/(1+V_S/V));

N1_dot=f2t*N2t+f3t*N3t+f3*N3-m1*N1^2-r1*N1-h1*F*N1
N2t_dot=x*r1*N1-m2t*N2t-r2t*N2t-h2t*F*N2t
N2_dot=(1-x)*r1*N1-m2*N2-r2*N2-h2*F*N2
N3t_dot=r2t*N2t-m3t*N3t-h3t*F*N3t
N3_dot=r2*N2-m3*N3-h3*F*N3

den_mu=0; mu1=0; mu2t=0; mu2=0; mu3t=0; mu3=0;
if h1~=0 den_mu=den_mu+(price(weight(s1))*weight(s1)*h1*N1)^-delta;
end
if h2t~=0 den_mu=den_mu+(price(weight(s2t))*weight(s2t)*h2t*N2t)^-delta;
end
if h2~=0 den_mu=den_mu+(price(weight(s2))*weight(s2)*h2*N2)^-delta;
end
if h3t~=0 den_mu=den_mu+(price(weight(s3t))*weight(s3t)*h3t*N3t)^-delta;
end
if h3~=0 den_mu=den_mu+(price(weight(s3))*weight(s3)*h3*N3)^-delta;
end
if h1~=0 mu1=(price(weight(s1))*weight(s1)*h1*N1)^-delta/den_mu;
end
if h2t~=0 mu2t=(price(weight(s2t))*weight(s2t)*h2t*N2t)^-delta/den_mu;
end
if h2~=0 mu2=(price(weight(s2))*weight(s2)*h2*N2)^-delta/den_mu;
end
if h3t~=0 mu3t=(price(weight(s3t))*weight(s3t)*h3t*N3t)^-delta/den_mu;
end
if h3~=0 mu3=(price(weight(s3))*weight(s3)*h3*N3)^-delta/den_mu;
end


CATCH=weight(s1)*h1*F*N1+weight(s2t)*h2t*F*N2t+weight(s2)*h2*F*N2+weight(s3t)*h3t*F*N3t+weight(s3)*h3*F*N3;

CATCH_eff_1=weight(s1)*h1*F*N1-mu1*CATCH_excess;
CATCH_eff_2t=weight(s2t)*h2t*F*N2t-mu2t*CATCH_excess;
CATCH_eff_2=weight(s2)*h2*F*N2-mu2*CATCH_excess;
CATCH_eff_3t=weight(s3t)*h3t*F*N3t-mu3t*CATCH_excess;
CATCH_eff_3=weight(s3)*h3*F*N3-mu3*CATCH_excess;

I=price(weight(s1))*CATCH_eff_1+price(weight(s2t))*CATCH_eff_2t+price(weight(s2))*CATCH_eff_2+price(weight(s3t))*CATCH_eff_3t+price(weight(s3))*CATCH_eff_3;

C=c_V*(1+Delta_C/(1+V_C/V))*V;

V_dot=r_V/p_V*(I-C)


DD1=1/(m1*N1+r1+alpha1*h1*F);
DD2t=1/(m2*(1+beta_m*xm)+r2*(1-beta_r*xm)+alpha2t*h2t*F);
DD2=1/(m2+r2+alpha2*h2*F);
DD3t=1/(m3t+alpha3t*h3t*F);
DD3=1/(m3+alpha3*h3*F);

R0=r1*DD1*((1-xm)*r2*DD2*DD3*f3+xm*(DD2t*f2t+r2*(1-beta_r*xm)*DD2t*DD3t*f3*(1-beta_f*xm)));

G=subs(diff(R0,xm),xm,x,0)

B=subs(diff(R0,xm,2),xm,x,0)

%%%%%%%%%%%%%%%%%%%%%%%%%% per vedere output troncati nella Commmand

% diary
% p=a;
% 
% b=-[diff(N1_dot,p), diff(N2t_dot,p), diff(N2_dot,p), diff(N3t_dot,p), diff(N3_dot,p), diff(V_dot,p)]
% 
% % b=b';
% 
% J=[diff(N1_dot,N1), diff(N1_dot,N2t), diff(N1_dot,N2), diff(N1_dot,N3t), diff(N1_dot,N3), diff(N1_dot,V);diff(N2t_dot,N1), diff(N2t_dot,N2t), diff(N2t_dot,N2), diff(N2t_dot,N3t), diff(N2t_dot,N3), diff(N2t_dot,V);diff(N2_dot,N1), diff(N2_dot,N2t), diff(N2_dot,N2), diff(N2_dot,N3t), diff(N2_dot,N3), diff(N2_dot,V);diff(N3t_dot,N1), diff(N3t_dot,N2t), diff(N3t_dot,N2), diff(N3t_dot,N3t), diff(N3t_dot,N3), diff(N3t_dot,V);diff(N3_dot,N1), diff(N3_dot,N2t), diff(N3_dot,N2), diff(N3_dot,N3t), diff(N3_dot,N3), diff(N3_dot,V);diff(V_dot,N1), diff(V_dot,N2t), diff(V_dot,N2), diff(V_dot,N3t), diff(V_dot,N3), diff(V_dot,V)]
% 
% % derivatives=J\b;
% 
% dGN=[diff(G,N1), diff(G,N2t), diff(G,N2), diff(G,N3t), diff(G,N3), diff(G,V)]
% 
% dGp=diff(G,p)
% 
% % res=dGp+dGN*derivatives;
% 
% diary off

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%



nit=101;

N1_grid=zeros(nit,nit);
N2t_grid=zeros(nit,nit);
N2_grid=zeros(nit,nit);
N3t_grid=zeros(nit,nit);
N3_grid=zeros(nit,nit);
V_grid=zeros(nit,nit);
Gxp=zeros(nit,nit);
Yield=zeros(nit,nit);

G00=zeros(nit);
E_grid=zeros(nit,nit);

r_V=1; i=0;
for j=0:(nit-1)
        x=0.01*j;
        opt=odeset('RelTol',1e-3,'AbsTol',1e-6);%,'NonNegative',[1 2 3 4 5 6]  
        [t,eq]=ode15s(sis,[0 1000000],[0.1 0.1 0.1 0.1 0.1 V0 r_V x],opt); 
        N1=eq(end,1)
        N2t=eq(end,2)
        N2=eq(end,3)
        N3t=eq(end,4)
        N3=eq(end,5)
        V=eq(end,6)
        
%         if (N1==0 && N2t==0 && N2==0 && N3t==0 && N3==0 && V~=0)
%             opt=odeset('RelTol',1e-3,'AbsTol',1e-6); 
%             [t,eq]=ode45(sis,[0 20000],[0.1 0.1 0.1 0.1 0.1 V0 r_V x],opt); 
%             N1=eq(end,1)
%             N2t=eq(end,2)
%             N2=eq(end,3)
%             N3t=eq(end,4)
%             N3=eq(end,5)
%             V=eq(end,6)
%         end
        
        N1_grid(j+1,i+1)=N1;
        N2t_grid(j+1,i+1)=N2t;
        N2_grid(j+1,i+1)=N2;
        N3t_grid(j+1,i+1)=N3t;
        N3_grid(j+1,i+1)=N3;
        V_grid(j+1,i+1)=V;
        Gxp(j+1,i+1)=eval(G);
        Yield(j+1,i+1)=eval(I);
        
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        if (i==0)
            G00(j+1)=Gxp(j+1,i+1);
        end
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
end
    

r_V=0;
for i=1:(nit-1)
    for j=0:(nit-1)
        V0barV=0.02*i;
        x=0.01*j;
        opt=odeset('RelTol',1e-3,'AbsTol',1e-6);%,'NonNegative',[1 2 3 4 5 6]  
        [t,eq]=ode15s(sis,[0 1000000],[0.1 0.1 0.1 0.1 0.1 V0barV*V_grid(j+1,1) r_V x],opt); 
        N1=eq(end,1)
        N2t=eq(end,2)
        N2=eq(end,3)
        N3t=eq(end,4)
        N3=eq(end,5)
        V=eq(end,6)
        
%         if (N1==0 && N2t==0 && N2==0 && N3t==0 && N3==0 && V~=0)
%             opt=odeset('RelTol',1e-3,'AbsTol',1e-6); 
%             [t,eq]=ode45(sis,[0 20000],[N1_grid(j+1,i) N2t_grid(j+1,i) N2_grid(j+1,i) N3t_grid(j+1,i) N3_grid(j+1,i) V0barV*V_grid(j+1,1) r_V x],opt); 
%             N1=eq(end,1)
%             N2t=eq(end,2)
%             N2=eq(end,3)
%             N3t=eq(end,4)
%             N3=eq(end,5)
%             V=eq(end,6)
%         end
        
        N1_grid(j+1,i+1)=N1;
        N2t_grid(j+1,i+1)=N2t;
        N2_grid(j+1,i+1)=N2;
        N3t_grid(j+1,i+1)=N3t;
        N3_grid(j+1,i+1)=N3;
        V_grid(j+1,i+1)=V;
        Gxp(j+1,i+1)=eval(G);
        Yield(j+1,i+1)=eval(I);
        
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        if (i==0)
            G00(j+1)=Gxp(j+1,i+1);
        end
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
    end
end

for i=0:(nit-1)
    E_grid(i+1,:)=Gxp(i+1,:)/G00(i+1);
end

E_grid_fig=E_grid;
for i=0:(nit-1)
    for j=0:(nit-1)
        if E_grid_fig(i+1,j+1)>1
            E_grid_fig(i+1,j+1)=1+1*(E_grid(i+1,j+1)-1)/(max(max(E_grid))-1);
        end
        if E_grid_fig(i+1,j+1)<0
            E_grid_fig(i+1,j+1)=-1*E_grid(i+1,j+1)/min(min(E_grid));
        end
    end
end


 save new_G_Y_rV_100_MAT___.mat
%  save G00_100_L.mat G00




figure;
image(real(E_grid),'CDataMapping','scaled');axis square;box on;hold on;
caxis([-1 2]);
ax = gca;
set(ax,'Ydir','Normal','Ylim',[1 101],'Xlim',[1 101]);
set(ax,'XTick',[1 51 101],'XTickLabel',{'0','1','2'},'FontSize',12);
set(ax,'YTick',[1 21 41 61 81 101],'YTickLabel',{'0','0.2','0.4','0.6','0.8','1'},'FontSize',12);
% set(ax,'Xdir','Reverse');
load('MyColormaps2','mycmap');
colormap(ax,mycmap);h=colorbar;set(h,'FontSize',12);
contour(N1_grid+N2t_grid+N2_grid+N3t_grid+N3_grid,[0.00001 0.00001],'w','LineWidth',2);
contour(N1_grid+N2t_grid+N2_grid+N3t_grid+N3_grid,[0 0],'w');
contour(V_grid,[0.00001 0.00001],'y','LineWidth',2);
contour(V_grid,[0 0],'y');
contour(Gxp,[0 0],'k','LineWidth',2);
contour(E_grid,[1 1],'k','LineWidth',1);
contour(E_grid,[0 0],'k','LineWidth',1);



figure;
h=image(Yield);axis square;box on;hold on;
set(h,'CDataMapping','scaled');
%  'EdgeColor', 'none',
% shading 'interp';
cRange= caxis;hSurfAx=(gca);
caxis([0 10]);
ax = gca;
set(ax,'Ydir','Normal','Ylim',[1 101],'Xlim',[1 101]);
set(ax,'XTick',[1 51 101],'XTickLabel',{'0','1','2'},'FontSize',12);
set(ax,'YTick',[1 21 41 61 81 101],'YTickLabel',{'0','0.2','0.4','0.6','0.8','1'},'FontSize',12);
% set(ax,'Xdir','Reverse');
%load('MyColormaps2','mycmap');
colormap(ax,jet);
h=colorbar;set(h,'FontSize',12);
contour(N1_grid+N2t_grid+N2_grid+N3t_grid+N3_grid,[0.00001 0.00001],'w','LineWidth',2);
% contour(N1_grid+N2t_grid+N2_grid+N3t_grid+N3_grid,[0 0],'w');
contour(V_grid,[0.00001 0.00001],'y','LineWidth',2);
% contour(V_grid,[0 0],'y');
contour(Gxp,[0 0],'k','LineWidth',2);
%contour(Yield,[1 1],'k','LineWidth',1);
% contour(Yield,[0 0],'k','LineWidth',1);
ylabel('Early-maturation probability, x','FontSize',12)
xlabel('Fleet density/free-market density, V_0/V*','FontSize',12)






figure;hold on;axis square;box on; 
plot([0 Yield(51,2:end)],'Color',[0, 0.5, 0],'LineWidth',1);
ax = gca;
set(ax,'xlim',[1 101],'ylim',[0 45],'XTick',[1 51 101],'YTick',[0 15 30 45],'XTickLabel',{'0','1','2'},'FontSize',12,'ycolor',[0, 0.5, 0]);
ylabel('Income','FontSize',12,'Color',[0, 0.5, 0])
xlabel('Fleet density/free-market density, V_0/V*','FontSize',12)

figure;hold on;axis square;box on; 
plot([23.6382 N1_grid(51,2:end)+N2t_grid(51,2:end)+N2_grid(51,2:end)+N3t_grid(51,2:end)+N3_grid(51,2:end)],'b','LineWidth',1);
ax = gca;
set(ax,'xlim',[1 101],'ylim',[0 30],'XTick',[1 51 101],'YTick',[0 10 20 30],'XTickLabel',{'0','1','2'},'FontSize',12,'ycolor','b');
ylabel('Stock density','FontSize',12,'Color','b')
xlabel('Fleet density/free-market density, V_0/V*','FontSize',12)

figure;hold on;axis square;box on; 
plot([0 V_grid(51,2:55) V_grid(51,55).*ones(1,46)],'k','LineWidth',1);
ax = gca;
set(ax,'xlim',[1 101],'ylim',[0 1.5],'XTick',[1 51 101],'XTickLabel',{'0','1','2'},'FontSize',12,'ycolor','k');
ylabel('Fleet density','FontSize',12,'Color','k')
xlabel('Fleet density/free-market density, V_0/V*','FontSize',12)


% figure;hold on;axis square;box on;
% plot(N1_grid(51,:),'LineWidth',0.25,'Color','k');plot(N2t_grid(51,:),'LineWidth',1.25,'Color','k');plot(N2_grid(51,:),'LineWidth',1.25,'Color','k');plot(N3t_grid(51,:),'LineWidth',2.5,'Color','k');plot(N3_grid(51,:),'LineWidth',2.5,'Color','k');
% ax = gca;
% set(ax,'XTick',[1 51 101],'XTickLabel',{'0','1','2'},'FontSize',12);




figure;hold on;axis square;box on; 
plot(Yield(:,51),'Color',[0, 0.5, 0],'LineWidth',1);
ax = gca;
set(ax,'xlim',[1 101],'ylim',[0 5],'XTick',[1 21 41 61 81 101],'YTick',[0 1 2 3 4 5],'XTickLabel',{'0','0.2','0.4','0.6','0.8','1'},'FontSize',12,'ycolor',[0, 0.5, 0]);
ylabel('Income','FontSize',12,'Color',[0, 0.5, 0])
xlabel('Early-maturation probability, x','FontSize',12)

figure;hold on;axis square;box on; 
plot(N1_grid(:,51)+N2t_grid(:,51)+N2_grid(:,51)+N3t_grid(:,51)+N3_grid(:,51),'b','LineWidth',1);
ax = gca;
set(ax,'xlim',[1 101],'ylim',[0 6],'XTick',[1 21 41 61 81 101],'YTick',[0 2 4 6 ],'XTickLabel',{'0','0.2','0.4','0.6','0.8','1'},'FontSize',12,'ycolor','b');
ylabel('Stock density','FontSize',12,'Color','b')
xlabel('Early-maturation probability, x','FontSize',12)

figure;hold on;axis square;box on; 
plot(V_grid(:,51),'k','LineWidth',1);
ax = gca;
set(ax,'xlim',[1 101],'ylim',[0 1.5],'XTick',[1 21 41 61 81 101],'XTickLabel',{'0','0.2','0.4','0.6','0.8','1'},'FontSize',12,'ycolor','k');
ylabel('Fleet density','FontSize',12,'Color','k')
xlabel('Early-maturation probability, x','FontSize',12)


% figure;hold on;axis square;box on;
% plot(N1_grid(:,51),'LineWidth',0.25,'Color','k');plot(N2t_grid(:,51),'LineWidth',1.25,'Color','k');plot(N2_grid(:,51),'LineWidth',1.25,'Color','k');plot(N3t_grid(:,51),'LineWidth',2.5,'Color','k');plot(N3_grid(:,51),'LineWidth',2.5,'Color','k');
% ax = gca;
% set(ax,'XTick',[1 21 41 61 81 101],'XTickLabel',{'0','0.2','0.4','0.6','0.8','1'},'FontSize',12);





% 
% 
% figure;
% image(real(E_grid),'CDataMapping','scaled');axis square;box on;hold on;
% caxis([-1 2]);
% ax = gca;
% set(ax,'Ydir','Normal');
% % set(ax,'Xdir','Reverse');
% load('MyColormaps','mycmap');
% colormap(ax,mycmap);colorbar;
% contour(N1_grid+N2t_grid+N2_grid+N3t_grid+N3_grid,[0.0001 0.0001],'w','LineWidth',2);
% contour(N1_grid+N2t_grid+N2_grid+N3t_grid+N3_grid,[0 0],'w');
% contour(V_grid,[0.0001 0.0001],'w','LineWidth',2);
% contour(V_grid,[0 0],'w');
% contour(Gxp,[0 0],'k','LineWidth',2);
% contour(E_grid,[1 1],'k','LineWidth',1);
% contour(E_grid,[0 0],'k','LineWidth',1);
% 


h=pcolor(Yield);hold on;
set(h, 'EdgeColor', 'none','CDataMapping','scaled');shading 'interp';cRange= caxis;hSurfAx=(gca);
contour(Gxp,[0 0],'k','LineWidth',2);hold on;
contour(N1_grid+N2t_grid+N2_grid+N3t_grid+N3_grid,[0.00001 0.00001],'w','LineWidth',2);hold on;
contour(N1_grid+N2t_grid+N2_grid+N3t_grid+N3_grid,[0 0],'w');hold on;
contour(V_grid,[0.00001 0.00001],'w','LineWidth',2);hold on;
contour(V_grid,[0 0],'w');hold on;
axis square;box on;colorbar;
caxis(cRange);
% 





% 
% figure;image(Gxp,'CDataMapping','scaled');axis square;box on;set(gca,'Ydir','Normal');colorbar;
% figure;contour(Gxp,'CDataMapping','scaled');axis square;box on;colorbar;
% figure;surf(Gxp,'CDataMapping','scaled');axis square;box on;colorbar;
% 
% figure;image(Yield,'CDataMapping','scaled');axis square;box on;set(gca,'Ydir','Normal');colorbar;
% figure;contour(Yield,'CDataMapping','scaled');axis square;box on;colorbar;
% figure;surf(Yield,'CDataMapping','scaled');axis square;box on;colorbar;
% 
% figure;image(Yield./V_grid,'CDataMapping','scaled');axis square;box on;set(gca,'Ydir','Normal');colorbar;
% figure;contour(Yield./V_grid,'CDataMapping','scaled');axis square;box on;colorbar;
% figure;surf(Yield./V_grid,'CDataMapping','scaled');axis square;box on;colorbar;
% 
% figure;image(E_grid,'CDataMapping','scaled');axis square;box on;set(gca,'Ydir','Normal');colorbar;
% figure;contour(E_grid,'CDataMapping','scaled');axis square;box on;colorbar;
% figure;surf(E_grid,'CDataMapping','scaled');axis square;box on;colorbar;
% 
% figure;image(E_grid_fig,'CDataMapping','scaled');axis square;box on;set(gca,'Ydir','Normal');colorbar;
% figure;contour(E_grid_fig,'CDataMapping','scaled');axis square;box on;colorbar;
% figure;surf(E_grid_fig,'CDataMapping','scaled');axis square;box on;colorbar;
% 
% figure;image(N1_grid+N2t_grid+N2_grid+N3t_grid+N3_grid,'CDataMapping','scaled');axis square;box on;set(gca,'Ydir','Normal');colorbar;
% figure;contour(N1_grid+N2t_grid+N2_grid+N3t_grid+N3_grid,'CDataMapping','scaled');axis square;box on;colorbar;
% figure;surf(N1_grid+N2t_grid+N2_grid+N3t_grid+N3_grid,'CDataMapping','scaled');axis square;box on;colorbar;
% 
% figure;image(V_grid,'CDataMapping','scaled');axis square;box on;set(gca,'Ydir','Normal');colorbar;
% figure;contour(V_grid,'CDataMapping','scaled');axis square;box on;colorbar;
% figure;surf(V_grid,'CDataMapping','scaled');axis square;box on;colorbar;
% 
% 
