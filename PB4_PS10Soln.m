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

% Qaug = eye(10);
% V = eye(8);      
% Raug = eye(2);
% W = eye(2);

% an LQ state feedback gain
Kaug = lqr(Aaug,Baug,Qaug,Raug);
K11 = Kaug(:, 1:8);
Ki = Kaug(:, 9:10);%Gain for the integrator states

% closed loop state equations, with state feedback
% Choose Csf and Dsf so that you output both y and u
ns = size(AP,1); %  # of states
no = size(CP,1);  %  # of outputs = # of inputs
Asf =  [AP-BP*K11 -BP*Ki;
    CP zeros(2,2)];
Bsf = [zeros(8,2);
    -1,0;
    0,-1];
Csf =  [CP,zeros(2,2);-Kaug];
Dsf =  zeros(4,2);%dont pass in a scalar O it will mess up the input resposnes

SF_evalues = eig(Asf);% check to make sure that closed loop is stable!!!



t = linspace(0,50,200);
CL_Flourine = step(Asf,Bsf,Csf,Dsf,1,t);

figure(1)
clf
 

subplot(2,2,1)
plot(t,CL_Flourine(:,1),'-',t,CL_Flourine(:,2),':')
%xlabel('time, seconds')
h = title('Step to $[F]$, SF');
  set(h,'interpreter','latex','fontsize',14); 
h = legend('$[F]$','$V_{bias}$');
  set(h,'interpreter','latex','fontsize',14); 
xlim([0 50])
subplot(2,2,2)
plot(t,CL_Flourine(:,3),'-',t,CL_Flourine(:,4),':')
%xlabel('time, seconds')
h = title('Step to $[F]$, SF');
  set(h,'interpreter','latex','fontsize',14); 
h = legend('RF Power','Throttle');
  set(h,'interpreter','latex','fontsize',14); 
xlim([0 50])

subplot(2,2,3)

CL_Vbias = step(Asf,Bsf,Csf,Dsf,2,t);
plot(t,CL_Vbias(:,1),'-',t,CL_Vbias(:,2),':')
h = xlabel('time, seconds');
  set(h,'interpreter','latex','fontsize',14); 
h = title('Step to $V_{bias}$, SF');
  set(h,'interpreter','latex','fontsize',14); 
h = legend('$[F]$','$V_{bias}$');
  set(h,'interpreter','latex','fontsize',14); 
xlim([0 50])

subplot(2,2,4)
plot(t,CL_Vbias(:,3),'-',t,CL_Vbias(:,4),':')
h = xlabel('time, seconds');
  set(h,'interpreter','latex','fontsize',14); 
h = title('Step to $V_{bias}$, SF');
  set(h,'interpreter','latex','fontsize',14); 
h = legend('RF Power','Throttle');
  set(h,'interpreter','latex','fontsize',14); 
xlim([0 50])
set(findall(gcf,'type','line'),'linewidth',2) 


% observer gain  -- note that you need to observer the plant states only
% Covariance matrices for loop transfer recovery observer
q = 0.5;
V = q^2*BP*BP';
W = eye(2);
 
L = lqr(AP',CP',V,W)';
obs_evalues = eig(AP-L*CP);% check to see that observer is stable




% Calculate step responses for the MIMO controller

K1 = Kaug(1:no,1:ns);
K2 = Kaug(1:no,ns+1:ns+no);

% state equations of closed loop system
% choose c_CL and d_CL so that you get the responses of both
% the outputs F and Vbias and the control signals Power and throttle
a_CL =    [AP, -BP*K11, -BP*Ki;
            L*CP, AP-BP*K11-L*CP, -BP*Ki;
            CP, zeros(2,8), zeros(2,2)];
          
b_CL =  [zeros(8,4);
          zeros(8,2), L;
          -eye(2), eye(2)];
c_CL =  [CP, zeros(2,10);
            zeros(2,8), -K11, -Ki];
         
d_CL =  zeros(4,4);

CL_evalues = eig(a_CL); % check to see that these evalues are those of
                        % Aaug-BaugKaug plus those of A-LC

                        % calculate step responses (these should be the same as with state
% feedback)

t = linspace(0,50,200);
CL_Flourine = step(a_CL,b_CL,c_CL,d_CL,1,t);

figure(2)
clf
 

subplot(2,2,1)
plot(t,CL_Flourine(:,1),'-',t,CL_Flourine(:,2),':')
%xlabel('time, seconds')
h = title('Step to $[F]$, obs');
  set(h,'interpreter','latex','fontsize',14); 
h = legend('$[F]$','$V_{bias}$');
  set(h,'interpreter','latex','fontsize',14); 
xlim([0 50])
subplot(2,2,2)
plot(t,CL_Flourine(:,3),'-',t,CL_Flourine(:,4),':')
%xlabel('time, seconds')
h=title('Step to $[F]$, obs');
  set(h,'interpreter','latex','fontsize',14); 
h = legend('RF Power','Throttle');
  set(h,'interpreter','latex','fontsize',14); 
xlim([0 50])
subplot(2,2,3)

CL_Vbias = step(a_CL,b_CL,c_CL,d_CL,2,t);
plot(t,CL_Vbias(:,1),'-',t,CL_Vbias(:,2),':')
h = xlabel('time, seconds');
  set(h,'interpreter','latex','fontsize',14); 
h = title('Step to $V_{bias}$, obs');
  set(h,'interpreter','latex','fontsize',14); 
h = legend('$[F]$','$V_{bias}$');
  set(h,'interpreter','latex','fontsize',14); 
xlim([0 50])
subplot(2,2,4)
plot(t,CL_Vbias(:,3),'-',t,CL_Vbias(:,4),':')
h = xlabel('time, seconds');
  set(h,'interpreter','latex','fontsize',14); 
h=title('Step to $V_{bias}$, obs');
  set(h,'interpreter','latex','fontsize',14); 
h = legend('RF Power','Throttle');
  set(h,'interpreter','latex','fontsize',14); 
xlim([0 50])
set(findall(gcf,'type','line'),'linewidth',2)


Lsf = ss(Aaug,Baug,Kaug,zeros(2,2));


w = logspace(-2,2,200);
% singular value plots
% state feedback open loop transfer function
sv_Lsf = sigma(Lsf,w);
% sensitivity function
Ssf = inv(eye(2)+Lsf);
sv_Ssf = sigma(Ssf,w);
% complementary sensitivity function
Tsf = eye(2)-Ssf;
sv_Tsf = sigma(Tsf,w);

% state space description of C(s) = C_obs(s).
% be careful -- a lot of people screw this up!!!!
AC =  [AP, -BP*K11, -BP*Ki;
         zeros(8,8), AP-BP*K11-L*CP, -BP*Ki;
         zeros(2,18)];
BC =  [zeros(8,4);
          zeros(8,2), L;
          -eye(2), eye(2)];
CC =  [zeros(2,8), -K11, -Ki];
Cobs = ss(AC,BC(:,3:4),CC,zeros(2,2));%slice out the last two states that correspond to the observer
% state space descripion of L_I(s) = C(s)P(s)
LI = Cobs*Ps;

% singular value plots
% input open loop transfer function with the observer

sv_LI = sigma(LI,w);
% singular value plots
% input sensitivity transfer function with the observer
SI = inv(eye(2)+LI);
sv_SI = sigma(SI,w);


% singular value plots
% input comp. sensitivity transfer function with the observer
TI = eye(2)-SI;
sv_TI = sigma(TI,w);




figure(3)
clf
 

loglog(w,sv_Lsf(1,:),'-',w,sv_Lsf(2,:),':',w,sv_LI(1,:),'-.',w,sv_LI(2,:),'--')
h = xlabel('$\omega$, rad/sec');
 set(h,'interpreter','latex','fontsize',14);
h=ylabel('magnitude');
 set(h,'interpreter','latex','fontsize',14);
h = title('open loop singular values, $L_{sf}$ and $L_I$');
 set(h,'interpreter','latex','fontsize',14);
h = legend('$\sigma_{max}(L_{sf})$','$\sigma_{min}(L_{sf})$','$\sigma_{max}(L_I)$','$\sigma_{min}(L_I)$');
 set(h,'interpreter','latex','fontsize',14);
axis([.01 100 .001 1000])
set(findall(gcf,'type','line'),'linewidth',2)

figure(4)
clf
 
loglog(w,sv_Ssf(1,:),'-',w,sv_Ssf(2,:),':',w,sv_SI(1,:),'-.',w,sv_SI(2,:),'--')
h = legend('$\sigma_{max}(S_{sf})$','$\sigma_{min}(S_{sf})$','$\sigma_{max}(S_I)$','$\sigma_{min}(S_I)$');
  set(h,'interpreter','latex','fontsize',14); 
h = title('singular values of sensitivity functions');
  set(h,'interpreter','latex','fontsize',14); 
h = xlabel('$\omega$, rad/sec');
  set(h,'interpreter','latex','fontsize',14); 
h = ylabel('magnitude');
  set(h,'interpreter','latex','fontsize',14); 
set(findall(gcf,'type','line'),'linewidth',2)

figure(5)
clf
 
loglog(w,sv_Tsf(1,:),'-',w,sv_Tsf(2,:),':',w,sv_TI(1,:),'-.',w,sv_TI(2,:),'--')
h = legend('$\sigma_{max}(T_{sf})$','$\sigma_{min}(T_{sf})$','$\sigma_{max}(T_I)$','$\sigma_{min}(T_I)$');
  set(h,'interpreter','latex','fontsize',14); 
h = title('singular values of complementary sensitivity functions');
  set(h,'interpreter','latex','fontsize',14); 
h = xlabel('$\omega$, rad/sec');
  set(h,'interpreter','latex','fontsize',14); 
h = ylabel('magnitude');
  set(h,'interpreter','latex','fontsize',14); 
axis([.01 100 .001 10])
set(findall(gcf,'type','line'),'linewidth',2)

% calculate noisy step responses with both loops closed



[a_CL2,b_CL2,c_CL2,d_CL2] = linmod('obs_sf_int_w_noise');
eig(a_CL2);
t = linspace(0,50,200);
F_noise = sqrt(0.01)*randn(size(t));
Vbias_noise = sqrt(0)*randn(size(t));
for i = 1:length(t)
	  one_input(i) = 1;
	  zero_input(i) = 0;
end
	  
u = [one_input',zero_input',zero_input',zero_input',F_noise',Vbias_noise'];
CL_Flourine = lsim(a_CL2,b_CL2,c_CL2,d_CL2,u,t);

u = [zero_input',one_input',zero_input',zero_input',F_noise',Vbias_noise'];
CL_Vbias = lsim(a_CL2,b_CL2,c_CL2,d_CL2,u,t);

figure(6)
clf
 
subplot(2,2,1)
plot(t,CL_Flourine(:,1),'-',t,CL_Flourine(:,2),':')
%xlabel('time, seconds')
h = title('Step to [F], MIMO');
  set(h,'interpreter','latex','fontsize',14); 
h = legend('[F]','$V_{bias}$');
  set(h,'interpreter','latex','fontsize',14); 

xlim([0 50])
subplot(2,2,2)
plot(t,CL_Flourine(:,3),'-',t,CL_Flourine(:,4),':')
%xlabel('time, seconds')
h = title('Step to [F], MIMO');
  set(h,'interpreter','latex','fontsize',14); 
h = legend('RF Power','Throttle');
  set(h,'interpreter','latex','fontsize',14); 
xlim([0 50])
subplot(2,2,3)
plot(t,CL_Vbias(:,1),'-',t,CL_Vbias(:,2),':')
h = xlabel('time, seconds');
  set(h,'interpreter','latex','fontsize',14); 
h = title('Step to $V_{bias}$, MIMO');
  set(h,'interpreter','latex','fontsize',14); 
h = legend('[F]','$V_{bias}$');
  set(h,'interpreter','latex','fontsize',14); 
xlim([0 50])
subplot(2,2,4)
plot(t,CL_Vbias(:,3),'-',t,CL_Vbias(:,4),':')
h = xlabel('time, seconds');
  set(h,'interpreter','latex','fontsize',14); 
h = title('Step to $V_{bias}$, MIMO');
  set(h,'interpreter','latex','fontsize',14); 
h = legend('RF Power','Throttle');
  set(h,'interpreter','latex','fontsize',14); 
xlim([0 50])
set(findall(gcf,'type','line'),'linewidth',2)


figure(7)
clf

[mag_Fnoise,phase_Fnoise] = bode(a_CL2,b_CL2,c_CL2,d_CL2,5,w);

loglog(w,mag_Fnoise(:,1),'-',w,mag_Fnoise(:,2),'--',w,mag_Fnoise(:,3),'-.',...
      w,mag_Fnoise(:,4),':')
h = xlabel('$\omega$, rad/sec');
  set(h,'interpreter','latex','fontsize',14); 
h = legend('$[F]$','$V_{bias}$','Power','Throttle');
 set(h,'interpreter','latex','fontsize',14); 
h = title('closed loop Bode plots of response to F noise');
 set(h,'interpreter','latex','fontsize',14); 
set(findall(gcf,'type','line'),'linewidth',2)


% singular value plots
% CSO, control response
LO = Ps*Cobs;
SO = inv(eye(2)+LO);
CSO = minreal(Cobs*SO);
sv_CSO = sigma(CSO,w);


figure(8)
clf

[magCSO,phaseCSO] = bode(CSO,w);
magCSO11 = magCSO(1,1,:);
magCSO12 = magCSO(1,2,:);
magCSO21 = magCSO(2,1,:);
magCSO22 = magCSO(2,2,:);


loglog(w,sv_CSO(1,:),'-',w,sv_CSO(2,:),':'...
     ,w,magCSO11(:),'-',w,magCSO12(:),'--',...
     w,magCSO21(:),'-.',w,magCSO22(:),':')
  axis([.1 10 .01 10])
h = legend('$\sigma_{max}(CS_O)$','$\sigma_{min}(CS_O)$','$|CS_{O11}|$','$|CS_{O12}|$','$|CS_{O21}|$','$|CS_{O22}|$');
  set(h,'interpreter','latex','fontsize',14); 
h = title('singular values and elements of $CS_O$');
  set(h,'interpreter','latex','fontsize',14); 
h = xlabel('$\omega$, rad/sec');
  set(h,'interpreter','latex','fontsize',14); 
set(findall(gcf,'type','line'),'linewidth',2)

figure(7)
figure(6)
figure(5)
figure(4)
figure(3)
figure(2)
figure(1)