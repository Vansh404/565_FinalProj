clearvars, close all
w = logspace(-1,1,100);
 
% Plant in engineering coordinates
s = tf('s');
% [F]/Power

P11 = (0.17*s+0.7)/(s^2 + 15*s + 26.7);
 

% Vbias/Power

P21 = 0.28/(s + 0.97);
 
% use a 2nd order Pade approximation (probably overkill) to 
%  approximate the throttle delay -- use the Matlab "Pade" command
[ndelay,ddelay] = pade(0.5,2);
delay_sys = tf(ndelay,ddelay);

% [F]/Throttle

P12 = -0.17/(s + 0.24);
 
% Vbias/Throttle

P22 = (2.41*s + 9.75)/(s^2 + 4*s + 0.7);
 
P = [P11 P12;P21 P22]*[1 0;0 delay_sys];

% Input scalings, based upon nominal operating point values
% RF Power: 1000 watts
% Throttle: 12.5% open
in_scale = diag([1000 12.5]);


% Output scalings, based upon nominal operating point values
% [F]: 30 (unitless)
% Vbias: 350 volts
out_scale = diag([30 350]);


% plant with scaling 

Ps = inv(out_scale)*P*in_scale;
[np11,dp11] = tfdata(Ps(1,1),'v');
[np12,dp12] = tfdata(Ps(1,2),'v');
[np21,dp21] = tfdata(Ps(2,1),'v');
[np22,dp22] = tfdata(Ps(2,2),'v');

figure(1)
clf
omegap = logspace(-2,1);
[mag11,phase11] = bode(Ps(1,1),omegap);
[mag21,phase21] = bode(Ps(2,1),omegap);
[mag12,phase12] = bode(Ps(1,2),omegap);
[mag22,phase22] = bode(Ps(2,2),omegap);
mag11 = squeeze(mag11);
mag21 = squeeze(mag21);
mag12 = squeeze(mag12);
mag22 = squeeze(mag22);
loglog(omegap,mag11,'-',omegap,mag12,'--',omegap,mag21,'-.',omegap,mag22,':')
h = xlabel('frequency, radians/second');
  set(h,'interpreter','latex','fontsize',14); 
h = legend('$P_{11}$','$P_{12}$','$P_{21}$','$P_{22}$');
  set(h,'interpreter','latex','fontsize',14); 
ylim([.01 10])
set(findall(gcf,'type','line'),'linewidth',2)

figure(2)
clf
 

% plot the poles and zeros of p11
pzmap(Ps(1,1))
title('poles and zeros of p11')

figure(3)
clf
 
bode(Ps(1,1),w)

% Design a controller for the first loop 

wl11=1; % to be tuned
wl12=0.8;

beta_l11=1.5; 
beta_l12 = 3.5;
l11=(beta_l11*s+wl11)/(s+beta_l11*wl11);
l12 =(beta_l12*s+wl12)/(s+beta_l12*wl12);
C11 =  (l11+l12)*1/s;

C11=(0.1/s)*((s+5)/(s+10));
%C11=tf(4);


% the "plant" in the second loop with the first loop closed
% you will probably generate a nonminimal realization
% that will need to be reduced
S1=1/(1+series(C11,P11));
P22t =  P22-series((P21),(C11))*series((S1),(P12));
P22t = minreal(P22t);

figure(4)
clf
pzmap(P22t)
title('poles and zeros of 2nd loop plant w/ 1st loop closed')

figure(5)
clf
bode(P22t,w)
title('Bode gain plot, 2nd loop plant w/ 1st loop closed')


% design a controller for the second loop



wl2 = 0.5;
beta_l2=2.5;
lead1=(beta_l2*s+wl2)/(s+beta_l2*wl2);
C22 = 2/s * lead1;
%C22=(1/s)*
%C22=tf(4);


[nc11,dc11] = tfdata(C11,'v');
[nc22,dc22] = tfdata(C22,'v'); 

RIE_dec
[a_CL2,b_CL2,c_CL2,d_CL2] = linmod('RIE_dec');


eig(a_CL2);


% calculate step responses with both loops closed

t = linspace(0,50,200);
CL_Flourine = step(a_CL2,b_CL2,c_CL2,d_CL2,1,t);
CL_Vbias = step(a_CL2,b_CL2,c_CL2,d_CL2,2,t);

figure(6)
clf
 
subplot(2,2,1)
plot(t,CL_Flourine(:,1),'-',t,CL_Flourine(:,2),':')
%xlabel('time, seconds')
h = title('Step to [F], Dec');
  set(h,'interpreter','latex','fontsize',14); 
h = legend('[F]','$V_{bias}$');
  set(h,'interpreter','latex','fontsize',14); 
xlim([0 50])
%ylim([0 1.4])
subplot(2,2,2)
plot(t,CL_Flourine(:,3),'-',t,CL_Flourine(:,4),':')
%xlabel('time, seconds')
h = title('Step to [F], Dec');
  set(h,'interpreter','latex','fontsize',14); 
h = legend('RF Power','Throttle');
  set(h,'interpreter','latex','fontsize',14); 
xlim([0 50])
%ylim([-1.5 1.5])
subplot(2,2,3)

plot(t,CL_Vbias(:,1),'-',t,CL_Vbias(:,2),':')
h = xlabel('time, seconds');
  set(h,'interpreter','latex','fontsize',14); 
h = title('Step to $V_{bias}$, Dec');
  set(h,'interpreter','latex','fontsize',14); 
h = legend('[F]','$V_{bias}$');
  set(h,'interpreter','latex','fontsize',14); 
xlim([0 50])
%ylim([-.2 1.4])
subplot(2,2,4)
plot(t,CL_Vbias(:,3),'-',t,CL_Vbias(:,4),':')
h = xlabel('time, seconds');
  set(h,'interpreter','latex','fontsize',14); 
h = title('Step to $V_{bias}$, Dec');
  set(h,'interpreter','latex','fontsize',14); 
h = legend('RF Power','Throttle');
  set(h,'interpreter','latex','fontsize',14); 
xlim([0 50])
set(findall(gcf,'type','line'),'linewidth',2)
%ylim([0 1.4])


% calculate noisy step responses with both loops closed


RIE_dec_noise
[a_CL2,b_CL2,c_CL2,d_CL2] = linmod('RIE_dec_noise');
eig(a_CL2);
t = linspace(0,50,200);
%  1% F noise, 0% Vbias noise -- you may wish to use different values
%  I don't have good figures to use -- at the time we did the designs,
%  F was a much noiser measurement
F_noise = sqrt(0.01)*randn(size(t));   
Vbias_noise = sqrt(0)*randn(size(t));   
for i = 1:length(t)
	  one_input(i) = 1;
	  zero_input(i) = 0;
end
	  
u = [one_input',zero_input',zero_input',zero_input',F_noise',Vbias_noise'];
CL_Flourine = lsim(a_CL2,b_CL2,c_CL2,d_CL2,u,t);


figure(7)
clf
 


subplot(2,2,1)
plot(t,CL_Flourine(:,1),'-',t,CL_Flourine(:,2),':')
%xlabel('time, seconds')
h = title('Step to [F], Dec');
  set(h,'interpreter','latex','fontsize',14); 
h = legend('[F]','$V_{bias}$');
  set(h,'interpreter','latex','fontsize',14); 
xlim([0 50])
ylim([0 1.4])

subplot(2,2,2)
plot(t,CL_Flourine(:,3),'-',t,CL_Flourine(:,4),':')
h = title('Step to [F], Dec');
  set(h,'interpreter','latex','fontsize',14); 
h = legend('RF Power','Throttle');
  set(h,'interpreter','latex','fontsize',14); 
xlim([0 50])
ylim([-1.5 1.5])

subplot(2,2,3)

u = [zero_input',one_input',zero_input',zero_input',F_noise',Vbias_noise'];
CL_Vbias = lsim(a_CL2,b_CL2,c_CL2,d_CL2,u,t);


plot(t,CL_Vbias(:,1),'-',t,CL_Vbias(:,2),':')
h = xlabel('time, seconds');
  set(h,'interpreter','latex','fontsize',14); 
h = title('Step to $V_{bias}$, Dec');
  set(h,'interpreter','latex','fontsize',14); 
h = legend('[F]','$V_{bias}$');
  set(h,'interpreter','latex','fontsize',14); 
xlim([0 50])
ylim([-.2 1.4])

subplot(2,2,4)
plot(t,CL_Vbias(:,3),'-',t,CL_Vbias(:,4),':')
h = xlabel('time, seconds');
  set(h,'interpreter','latex','fontsize',14); 
h = title('Step to $V_{bias}$, Dec');
  set(h,'interpreter','latex','fontsize',14); 
h = legend('RF Power','Throttle');
  set(h,'interpreter','latex','fontsize',14); 
xlim([0 50])
ylim([0 1.4])
set(findall(gcf,'type','line'),'linewidth',2)



% compute output sensitivity and complementary sensitivity functions
% with scaled plant and controller
C = [C11 0;0 C22];

SO =  eye(2)*inv(eye(2)+P*C);
%TO =  eye(2)-SO;
TO=(P*C)*inv(eye(2)+P*C);
figure(8)
clf

sv_SO = sigma(SO,w);
[magSO,phaseSO] = bode(SO,w);
magSO11 = magSO(1,1,:);
magSO12 = magSO(1,2,:);
magSO21 = magSO(2,1,:);
magSO22 = magSO(2,2,:);
loglog(w,sv_SO(1,:),'-',w,sv_SO(2,:),':'...
     ,w,magSO11(:),'-',w,magSO12(:),'--',...
     w,magSO21(:),'-.',w,magSO22(:),':')
  axis([.1 10 .01 10])
h = legend('$\sigma_{max}(S_O)$','$\sigma_{min}(S_O)$','$|S_{O11}|$','$|S_{O12}|$','$|S_{O21}|$','$|S_{O22}|$');
  set(h,'interpreter','latex','fontsize',14); 
h = title('output sensitivity function $S_O$');
  set(h,'interpreter','latex','fontsize',14); 
h = xlabel('$\omega$, rad/sec');
  set(h,'interpreter','latex','fontsize',14); 
set(findall(gcf,'type','line'),'linewidth',2)


figure(9)
clf

% input sensitivity and complementary sensitivity functions

SI =eye(2)*inv(eye(2)+C*P);  
TI =  eye(2)-SI;
[magSI,phaseSI] = bode(SI,w);
sv_SI = sigma(SI,w);
magSI11 = magSI(1,1,:);
magSI12 = magSI(1,2,:);
magSI21 = magSI(2,1,:);
magSI22 = magSI(2,2,:);
loglog(w,sv_SI(1,:),'-',w,sv_SI(2,:),':'...
     ,w,magSI11(:),'-',w,magSI12(:),'--',...
     w,magSI21(:),'-.',w,magSI22(:),':')
 axis([.1 10 .01 10])
h = legend('$\sigma_{max}(S_I)$','$\sigma_{min}(S_I)$','$|S_{I11}|$','$|S_{I12}|$','$|S_{I21}|$','$|S_{I22}|$');
  set(h,'interpreter','latex','fontsize',14); 
h = title('input sensitivity function $S_I$');
  set(h,'interpreter','latex','fontsize',14); 
h = xlabel('$\omega$, rad/sec');
  set(h,'interpreter','latex','fontsize',14); 
set(findall(gcf,'type','line'),'linewidth',2)


figure(10)
clf

sv_TO = sigma(TO,w);

 
[magTO,phaseTO] = bode(TO,w);
magTO11 = magTO(1,1,:);
magTO12 = magTO(1,2,:);
magTO21 = magTO(2,1,:);
magTO22 = magTO(2,2,:);
loglog(w,sv_TO(1,:),'-',w,sv_TO(2,:),':'...
     ,w,magTO11(:),'-',w,magTO12(:),'--',...
     w,magTO21(:),'-.',w,magTO22(:),':')
  axis([.1 10 .01 10])
h = legend('$\sigma_{max}(T_O)$','$\sigma_{min}(T_O)$','$|T_{O11}|$','$|T_{O12}|$','$|T_{O21}|$','$|T_{O22}|$');
  set(h,'interpreter','latex','fontsize',14); 
h = title('output complementary sensitivity function $T_O$');
  set(h,'interpreter','latex','fontsize',14); 
h = xlabel('$\omega$, rad/sec');
  set(h,'interpreter','latex','fontsize',14);
set(findall(gcf,'type','line'),'linewidth',2)


figure(11)
clf

sv_TI = sigma(TI,w);

 
[magTI,phaseTI] = bode(TI,w);
magTI11 = magTI(1,1,:);
magTI12 = magTI(1,2,:);
magTI21 = magTI(2,1,:);
magTI22 = magTI(2,2,:);
loglog(w,sv_TI(1,:),'-',w,sv_TI(2,:),':'...
     ,w,magTI11(:),'-',w,magTI12(:),'--',...
     w,magTI21(:),'-.',w,magTI22(:),':')
 axis([.1 10 .01 10])
h = legend('$\sigma_{max}(T_I)$','$\sigma_{min}(T_I)$','$|T_{I11}|$','$|T_{I12}|$','$|T_{I21}|$','$|T_{I22}|$');
  set(h,'interpreter','latex','fontsize',14); 
h = title('input complementary sensitivity function $T_I$');
  set(h,'interpreter','latex','fontsize',14); 
h = xlabel('$\omega$, rad/sec');
  set(h,'interpreter','latex','fontsize',14);
set(findall(gcf,'type','line'),'linewidth',2)
