% Plant in engineering coordinates
clearvars,close all
% [F]/Power
np11 = [0.17   0.7];
dp11 = [1  15   26.7];

% Vbias/Power
np21 = 0.28;
dp21 = [1  0.97];

% 2nd order pade approximation to throttle delay
[ndelay,ddelay] = pade(0.5,2);

% [F]/Throttle
np12 =  -0.17;
dp12 = [1  0.24];

% Vbias/Throttle
np22 =  [2.41  9.75];
dp22 =  [1  4  0.7];

% Input scalings, based upon nominal operating point values
% RF Power: 1000 watts
% Throttle: 12.5% open
in_scale = diag([1000 12.5]);


% Output scalings, based upon nominal operating point values
% [F]: 30 (unitless)
% Vbias: 350 volts
out_scale = diag([30 350]);


% Scaled plant
np11 = np11*in_scale(1,1)/out_scale(1,1);
np12 = -0.17*in_scale(2,2)/out_scale(1,1);
np21 = np21*in_scale(1,1)/out_scale(2,2);
np22 = [2.41 9.75]*in_scale(2,2)/out_scale(2,2);
% Both loops open

nc11 = 0;
dc11 = 1;
nc22 = 0;
dc22 = 1;

% calculate state space description of plant by calculating a state space
% description of the feedback system with both 
% controllers set to zero

% NOTE: the delay should not be included in the transfer functions p11, p12, etc
% because the SIMULINK file handles it separately
 
[Asys,Bsys,Csys,Dsys] = linmod('RIE_dec1');
P_sys = [Asys Bsys(:,[3:4]);Csys([1:2],:) Dsys([1:2],[3:4])];

ns = size(Asys,1); %  # of states
no = size(Csys([3:4],:),1);  %  # of outputs = # of inputs
AP = Asys;
BP = Bsys(:,[3:4]);
CP = Csys([1:2],:);
DP = Dsys([1:2],[3:4]);

Ps  = ss(Asys, Bsys(:,[3:4]),Csys([1:2],:), Dsys([1:2],[3:4]));

% augment state equations so that you can do integral control
Aaug =  [AP,zeros(8,2);
    CP, zeros(2,2)];
Baug = [BP;zeros(2,2)]; 
Caug = [CP,zeros(2,2)]; 
Daug =  0 ;

% Here you should insert your weighting matrices
%Brysons rule
Q1=[1/0.2^2, 0;
    0, 1/0.2^2];
Q=CP'*Q1*CP;
QI=[1/1.5^2, 0;
    0, 1/1.5^2];
Qaug=[Q, zeros(8,2);
    zeros(2,8), QI];
% Raug=[0.5, 0;
%     0, 1/100^2];
Raug = QI;     
Qaug = eye(10);
V = eye(8);      
Raug = eye(2);
W = eye(2);

Kaug = lqr(Aaug,Baug,Qaug,Raug);
K11 = Kaug(:, 1:8);
Ki = Kaug(:, 9:10);%Gain for the integrator states
G=pinv(Caug*pinv(-Aaug+Baug*Kaug)*Baug);
% observer gain  -- note that you need to observer the plant states only
L = lqr(AP',CP',V,W)';

omega = logspace(-2,2);
t = linspace(0,50);
 
% Bode plots of scaled plant transfer function
figure(1)
clf

 [magP11,phaseP11] = bode(Ps(1,1),omega);
 magP11 = squeeze(magP11);phaseP11 = squeeze(phaseP11);
 [magP12,phaseP12] = bode(Ps(1,2),omega);
 magP12 = squeeze(magP12);phaseP12 = squeeze(phaseP12);
 [magP21,phaseP21] = bode(Ps(2,1),omega);
 magP21 = squeeze(magP21);phaseP21 = squeeze(phaseP21);
 [magP22,phaseP22] = bode(Ps(2,2),omega);
 magP22 = squeeze(magP22);phaseP22 = squeeze(phaseP22);

 subplot(2,1,1)
loglog(omega,magP11,'-',omega,magP12,'--',omega,magP21,'-.',omega,magP22,':')
 h = title('plant transfer functions');
 set(h,'interpreter','latex','fontsize',14);
 h = legend('$P(1,1)$','$P(1,2)$','$P(2,1)$','$P(2,2)$','Location','Southwest');
 set(h,'interpreter','latex','fontsize',14);
 subplot(2,1,2)
 semilogx(omega,phaseP11,'-',omega,phaseP12,'--',omega,phaseP21,'-.',omega,phaseP22,':')
 h = xlabel('frequency, rad/sec');
 set(h,'interpreter','latex','fontsize',14);
 set(findall(gcf,'type','line'),'linewidth',2)

 % equivalent compensator:
%   Ceq = (-K(sI-A+BK)^(-1)B+I)KI/s
%       = (I+K(sI-A)^(-1)B)^(-1)KI/s
% use state space do not use the "s" notation!
Aeqc=[AP-BP*K11 -BP*Ki;CP zeros(2,2)];
Beqc=[zeros(8,1);
    -1;
    0];
Ceqc=[CP,zeros(2,2)];  
Deqc=zeros(2,1);
%%%%%
% Compensator state-space matrices
K=K11;
KI=Ki;
A_comp = [AP - BP*K,    -BP*KI;
          CP,          zeros(2,2)];

B_comp = [zeros(8,2);
          -eye(2)]; 

C_comp = [-K, -KI];
%C_comp=[CP,zeros(2,2)];

D_comp = zeros(2,2);
%%%
s=tf('s');
Ceq= ss(A_comp,B_comp,C_comp,D_comp);
% Initialize the result matrix with same size as G
inside= tf(ss(AP, BP, K11, 0));
Ceq = (eye(2) + inside)\(Ki.*tf(1,[1,0]));



Ceq1= inv(eye(2)+ (K11 *inv(s*eye(8)-AP)*BP))* Ki/s ;
Ceq1=ss(Ceq1);
%%%%% soo many compensators...
wl11=2; % to be tuned
wl12=9;
s=tf('s');
beta_l11=1.5; 
beta_l12 = 5.5;
l11=(beta_l11*s+wl11)/(s+beta_l11*wl11);
l12 =(beta_l12*s+wl12)/(s+beta_l12*wl12);
Cd1 = (l11+l12)*0.1/s;
%Cd1=(0.1/s)*((s+5)/(s+10));


wl2 = 0.5;
beta_l2=2.5;
lead1=(beta_l2*s+wl2)/(s+beta_l2*wl2);
Cd2=0.4/s * lead1;

Ceq = [Cd1 Cd1;
        -Cd2 Cd2;];
%%%%


% Bode plots of equivalent compensator transfer function
figure(2)
clf
 [magCeq11,phaseCeq11] = bode(Ceq(1,1),omega);
 magCeq11 = squeeze(magCeq11);phaseCeq11 = squeeze(phaseCeq11);
 [magCeq12,phaseCeq12] = bode(Ceq(1,2),omega);
 magCeq12 = squeeze(magCeq12);phaseCeq12 = squeeze(phaseCeq12);
 [magCeq21,phaseCeq21] = bode(Ceq(2,1),omega);
 magCeq21 = squeeze(magCeq21);phaseCeq21 = squeeze(phaseCeq21);
 [magCeq22,phaseCeq22] = bode(Ceq(2,2),omega);
 magCeq22 = squeeze(magCeq22);phaseCeq22 = squeeze(phaseCeq22);

 subplot(2,1,1)
 loglog(omega,magCeq11,'-',omega,magCeq12,'--',omega,magCeq21,'-.',omega,magCeq22,':')
 ylim([.001 10])
h = title('equivalent compensator');
set(h,'interpreter','latex','fontsize',14);
h = legend('$C_{eq}(1,1)$','$C_{eq}(1,2)$','$C_{eq}(2,1)$','$C_{eq}(2,2)$');
set(h,'interpreter','latex','fontsize',14);

 subplot(2,1,2)
semilogx(omega,phaseCeq11,'-',omega,phaseCeq12,'--',omega,phaseCeq21,'-.',omega,phaseCeq22,':')
h = xlabel('frequency, rad/sec');
set(h,'interpreter','latex','fontsize',14);
set(findall(gcf,'type','line'),'linewidth',2) 
 
 
 % plot poles and zeros of Ceq(2,2) so that we can approximate by low order
 % controller Cd2
 figure(3)
 clf
 Ceq22 = minreal(Ceq(2,2));
 pzmap(Ceq22)
 h = title('pole/zero map of $C_{eq}(2,2)$');
 set(h,'interpreter','latex','fontsize',14);
 set(findall(gcf,'type','line'),'linewidth',2)
 
 Ceq22zpk = zpk(Ceq22);
 s = tf('s');


 wl2 = 0.5;
beta_l2=2.5;
lead1=(beta_l2*s+wl2)/(s+beta_l2*wl2);
 % Cd2 should approximate Ceq(2,2)
 Cd2 =   0.4/s * lead1;
 
 % plot poles and zeros of Ceq(1,1) so that we can approximate by low order
 % controller Cd1
 figure(4)
 clf
 Ceq11 = minreal(Ceq(1,1));
 pzmap(Ceq11)
 h = title('pole/zero map of $C_{eq}(1,1)$');
 set(h,'interpreter','latex','fontsize',14);
 set(findall(gcf,'type','line'),'linewidth',2)
 
 Ceq11zpk = zpk(Ceq11);

 % Cd1 should approximate Ceq(1,1)
 wl11=2; % to be tuned
wl12=9;
s=tf('s');
beta_l11=1.5; 
beta_l12 = 5.5;
l11=(beta_l11*s+wl11)/(s+beta_l11*wl11);
l12 =(beta_l12*s+wl12)/(s+beta_l12*wl12);

 Cd1 = (l11+l12)*0.2/s;
 
% Capp should approximate Ceq
figure(5)
clf

 bode(Ceq11,'b-',Cd1,'g--',Ceq22,'r-.',Cd2,'c:',omega)
h = legend('$C\_{eq}(1,1)$','$C\_{d1}$','$C\_{eq}(2,2)$','$C\_{d2}$');
set(h,'interpreter','latex','fontsize',14);
 set(findall(gcf,'type','line'),'linewidth',2)
  
Capp = [ Cd1   Cd1;-Cd2  Cd2];

SOapp = inv(eye(2)+Ps*Capp);
TOapp = eye(2)-SOapp;

SOeq = inv(eye(2)+Ps*Ceq);
TOeq = eye(2)-SOeq;


figure(6)
clf

step(TOeq,'b-',TOapp,'g--',t)
h = title('step response with $C_{eq}$ and approximation');
set(h,'interpreter','latex','fontsize',14);
h = legend('with $C\_{eq}$','with approx to $C\_{eq}$');
set(h,'interpreter','latex','fontsize',14);
set(findall(gcf,'type','line'),'linewidth',2)