

P0 = [13.2   -6.77   0.37;
          -1.0   0.973   0;
          0.123   0.0682   0.011];
      
      
DI = [10 0 0;0 15 0;0 0 800];

DO = [400 0 0;0 10 0;0 0 5];


PN0 = inv(DO)*P0*DI

[LSV,Sigma,RSV] = svd(PN0)

kappa = cond(PN0)

worst_command = LSV(:,3)

worst_control = RSV(:,3)/Sigma(3,3)


PN02x2 = PN0([1,3],[1,3])

Sigma = svd(PN02x2)

kappa_new = cond(PN02x2)