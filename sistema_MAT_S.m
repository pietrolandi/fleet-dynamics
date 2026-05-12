function dydt=sistema_MAT_S(t,y)


alpha1=0;
alpha2t=1;
alpha2=0;
alpha3t=0;
alpha3=0;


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


r_V=1;
gamma=0;
aT=0;
tau=0;
Delta_S=0;
CATCH_excess=0;




N1=y(1);
N2t=y(2);
N2=y(3);
N3t=y(4);
N3=y(5);
V=y(6);
r_V=y(7);
x=y(8);






r2t=r2*(1-beta_r*x);
f3t=f3*(1-beta_f*x);
m2t=m2*(1+beta_m*x);

price = @(w) k_p*w;
weight = @(s) k_w*s^teta_w;

if gamma==0
    den_h=alpha1+alpha2t+alpha2+alpha3t+alpha3;
    h1=alpha1/den_h;
    h2t=alpha2t/den_h;
    h2=alpha2/den_h;
    h3t=alpha3t/den_h;
    h3=alpha3/den_h;
else
den_h=(price(weight(s1))*weight(s1)*alpha1*N1)^gamma+(price(weight(s2t))*weight(s2t)*alpha2t*N2t)^gamma+(price(weight(s2))*weight(s2)*alpha2*N2)^gamma+(price(weight(s3t))*weight(s3t)*alpha3t*N3t)^gamma+(price(weight(s3))*weight(s3)*alpha3*N3)^gamma;
h1=(price(weight(s1))*weight(s1)*alpha1*N1)^gamma/den_h;
h2t=(price(weight(s2t))*weight(s2t)*alpha2t*N2t)^gamma/den_h;
h2=(price(weight(s2))*weight(s2)*alpha2*N2)^gamma/den_h;
h3t=(price(weight(s3t))*weight(s3t)*alpha3t*N3t)^gamma/den_h;
h3=(price(weight(s3))*weight(s3)*alpha3*N3)^gamma/den_h;
end

F=(a0+aT)*V/(1+h1*(a0+aT)*tau*N1+h2t*(a0+aT)*tau*N2t+h2*(a0+aT)*tau*N2+h3t*(a0+aT)*tau*N3t+h3*(a0+aT)*tau*N3+Delta_S/(1+V_S/V));

N1_dot=f2t*N2t+f3t*N3t+f3*N3-m1*N1^2-r1*N1-h1*F*N1;
N2t_dot=x*r1*N1-m2t*N2t-r2t*N2t-h2t*F*N2t;
N2_dot=(1-x)*r1*N1-m2*N2-r2*N2-h2*F*N2;
N3t_dot=r2t*N2t-m3t*N3t-h3t*F*N3t;
N3_dot=r2*N2-m3*N3-h3*F*N3;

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

V_dot=r_V/p_V*(I-C);



dydt=[N1_dot;N2t_dot;N2_dot;N3t_dot;N3_dot;V_dot;0;0];

end