%% Ananthula Abhivardhan
%% 228070134
%% Ae686- Assignment 4

clc; clear; close all;


%% Given Paramters

rho = 1.225;

Nb = 4;
R = 8.18;
c = 0.46;
Cd0 = 0.01;
Cla = 5.73;
Omega = 27;
nu_beta = 1.04;
gamma = 8;

W = 70000;

theta_tw = 0;
e = 0;
h = 1.83;
l_T = 9.75;
f = 1.85;

x_cg = -0.6;
y_cg = 0;

M_xF = 0;
M_yF = 0;

k_h = 1.15;
m_blade = 1;

CW = W/(rho*(pi*R^2)*(Omega*R)^2);
sigma = (Nb*c)/(pi*R);
del_psi = deg2rad(1);

%% INITIAL GUESS

X = [deg2rad(1);
     deg2rad(1);
     deg2rad(1);
     deg2rad(1);
     deg2rad(1);
     k_h*sqrt(CW/2)];

mu = 0;


%% NEWTON LOOP


while true

    [beta,beta_dot,beta_ddot] = blade_flap_only(mu,X(6),X(1),X(2),X(3),...
        nu_beta,gamma,theta_tw,del_psi,10);

    [fx,fy,fz,mx,my,mz] = calc_hub_forces(mu,beta,beta_dot,beta_ddot,X,...
        rho,c,Cla,Cd0,Omega,R,e,m_blade,theta_tw,del_psi);

    [res,T,H,Y,D,Q,Y_F,Fx,Fy,Fz,Mx,My,Mz] = find_residual(mu,X,fx,fy,fz,mx,my,mz,...
        rho,R,Omega,f,sigma,Cd0,k_h,W,h,x_cg,y_cg,M_xF,M_yF,l_T,Nb,del_psi);

    J = find_jacobian(mu,X,res,...
        rho,c,Cla,Cd0,Omega,R,e,m_blade,theta_tw,...
        nu_beta,gamma,del_psi,f,sigma,k_h,W,h,x_cg,y_cg,M_xF,M_yF,l_T,Nb);

    if ~isfinite(cond(J)) || cond(J) > 1e10
        dX = -pinv(J)*res;
    else
        dX = -J\res;
    end

    X = X + dX;

    if norm(res) < 1e-6
        break;
    end

end


%% RESULTS

CT = T/(rho*(pi*R^2)*(Omega*R)^2);

disp(['CW = ', num2str(CW)])
disp(['CT = ', num2str(real(CT))])
disp(['theta_0 = ', num2str(real(X(1)))])
disp(['theta_1c = ', num2str(real(X(2)))])
disp(['theta_1s = ', num2str(real(X(3)))])
disp(['alpha_s = ', num2str(real(X(4)))])
disp(['phi_s = ', num2str(real(X(5)))])
disp(['lambda = ', num2str(real(X(6)))])


%% PLOTS 

psi = 0:del_psi:2*pi;

%% Hub Forces (rotating frame)
figure
plot(rad2deg(psi), real(fx), 'r-', 'LineWidth',1.8); hold on
plot(rad2deg(psi), real(fy), 'b--', 'LineWidth',1.8);
plot(rad2deg(psi), real(fz), 'k:', 'LineWidth',2);
xlabel('\psi (deg)')
ylabel('Force (N)')
legend('fx','fy','fz','Location','best')
title('Hub Forces Variation with Azimuth')
grid on

%%%% Observations: Hub Forces (Rotating Frame)
%% f_z is dominant, representing lift, and remains nearly constant with small periodic variation.
%% f_y shows noticeable oscillation due to flapping-induced in-plane forces.
%% f_x is relatively small, indicating minor drag/thrust imbalance in hover.
%% All forces show smooth periodic behavior, confirming steady-state rotor response.

%% Hub Moments (rotating frame)
figure
plot(rad2deg(psi), real(mx), 'm-', 'LineWidth',1.8); hold on
plot(rad2deg(psi), real(my), 'c--', 'LineWidth',1.8);
plot(rad2deg(psi), real(mz), 'g-.', 'LineWidth',1.8);
xlabel('\psi (deg)')
ylabel('Moment (N-m)')
legend('mx','my','mz','Location','best')
title('Hub Moments Variation with Azimuth')
grid on

%% Observations: Hub Moments (Rotating Frame)
%% M_x is the dominant moment component, indicating significant flapping-induced bending.
%% M_y is nearly zero, as expected due to symmetry and no pitching moment contribution.
%% M_z shows small oscillations due to aerodynamic torque variations.
%% Periodic variation confirms stable rotor dynamics.

%% Non Dimensional Vertical Shear (blade-wise)
nd_factor = rho*(Omega*R)^2 * c * R;
fz_nd = fz / nd_factor;

figure; hold on;
styles = {'r-','b--','k:','g-.'};

for b = 1:Nb
    psi_shift = mod(psi + (b-1)*2*pi/Nb, 2*pi);
    [psi_sorted, idx] = sort(psi_shift);
    plot(rad2deg(psi_sorted), fz_nd(idx), styles{b}, 'LineWidth',1.8);
end

xlabel('\psi (deg)')
ylabel('F_z / (\rho \Omega^2 c R)')
legend('Blade 1','Blade 2','Blade 3','Blade 4','Location','best')
title('Non Dimensrional Vertical Shear - Rotating Frame')
grid on

%%%% Observations: Non-Dimensional Vertical Shear
%% All blades exhibit identical shear distributions with phase shifts due to rotor rotation.
%% Each blade is separated by 90°, corresponding to the 4-blade configuration.
%% The sinusoidal variation reflects cyclic aerodynamic loading.
%% Smooth and symmetric behavior indicates correct flapping and load distribution.

%% Forces in fixed frame
figure
plot(rad2deg(psi), Fx, 'r-', 'LineWidth',1.8); hold on
plot(rad2deg(psi), Fy, 'b--', 'LineWidth',1.8);
plot(rad2deg(psi), Fz, 'k:', 'LineWidth',2);
xlabel('\psi (deg)')
ylabel('Force (N)')
legend('Fx','Fy','Fz','Location','best')
title('Forces in Fixed Frame')
grid on

%%%% Observations: Forces in Fixed Frame
%% F_z remains nearly constant and balances the weight, representing thrust.
%% F_x and F_y are small, indicating negligible horizontal forces in hover.
%% Small oscillations arise due to transformation from rotating to fixed frame.
%% The behavior confirms proper trim condition of the rotor system.

%% Moments in fixed frame
figure
plot(rad2deg(psi), Mx, 'm-', 'LineWidth',1.8); hold on
plot(rad2deg(psi), My, 'c--', 'LineWidth',1.8);
plot(rad2deg(psi), Mz, 'g-.', 'LineWidth',1.8);
xlabel('\psi (deg)')
ylabel('Moment (N-m)')
legend('Mx','My','Mz','Location','best')
title('Moments in Fixed Frame')
grid on

%%%% Observations: Moments in Fixed Frame
%% M_x and M_y show variation due to rotor flapping and dynamic coupling.
%% M_z remains predominantly negative, representing aerodynamic torque.
%% Oscillatory trends indicate periodic loading over azimuth.
%% Mean values remain bounded, confirming equilibrium trim state.

%% FUNCTIONS


function J = find_jacobian(mu,X,res,...
    rho,c,Cla,Cd0,Omega,R,e,m_blade,theta_tw,...
    nu_beta,gamma,del_psi,f,sigma,k_h,W,h,x_cg,y_cg,M_xF,M_yF,l_T,Nb)

n = length(X);
J = zeros(n,n);

for j=1:n
    Xp = X;
    dx = 1e-6;
    Xp(j) = X(j) + dx;

    [beta,beta_dot,beta_ddot] = blade_flap_only(mu,Xp(6),Xp(1),Xp(2),Xp(3),...
        nu_beta,gamma,theta_tw,del_psi,10);

    [fx,fy,fz,mx,my,mz] = calc_hub_forces(mu,beta,beta_dot,beta_ddot,Xp,...
        rho,c,Cla,Cd0,Omega,R,e,m_blade,theta_tw,del_psi);

    [res1,~,~,~,~,~,~,~,~,~,~,~,~] = find_residual(mu,Xp,fx,fy,fz,mx,my,mz,...
        rho,R,Omega,f,sigma,Cd0,k_h,W,h,x_cg,y_cg,M_xF,M_yF,l_T,Nb,del_psi);

    J(:,j) = (res1-res)/dx;
end
end

%% --------------------------------

function [res,T,H,Y,D,Q,Y_F,Fx,Fy,Fz,Mx,My,Mz] = find_residual(mu,X,fx,fy,fz,mx,my,mz,...
    rho,R,Omega,f,sigma,Cd0,k_h,W,h,x_cg,y_cg,M_xF,M_yF,l_T,Nb,del_psi)

U = mu*Omega*R;
psi = 0:del_psi:2*pi;

Fx=zeros(size(psi)); Fy=Fx; Fz=Fx;
Mx=Fx; My=Fx; Mz=Fx;

for i=1:length(psi)
    for m=1:Nb

        psi_m = psi(i)+(m-1)*2*pi/Nb;
        j = round(psi_m/del_psi)+1;
        j = min(j,length(fx));

        Fx(i)=Fx(i)+(fx(j)*sin(psi_m)+fy(j)*cos(psi_m));
        Fy(i)=Fy(i)+(-fx(j)*cos(psi_m)+fy(j)*sin(psi_m));
        Fz(i)=Fz(i)+fz(j);

        Mx(i)=Mx(i)+(mx(j)*sin(psi_m)+my(j)*cos(psi_m));
        My(i)=My(i)+(-mx(j)*cos(psi_m)+my(j)*sin(psi_m));
        Mz(i)=Mz(i)+mz(j);
    end
end

T = mean(Fz);
H = mean(Fx);
Y = mean(Fy);

D = 0.5*rho*(U^2)*f;

CT = T/(rho*pi*R^2*(Omega*R)^2);
CP = sigma*Cd0/8 + k_h*(CT^1.5)/sqrt(2);
Q = 0.5*rho*pi*R^2*(Omega*R)^3*CP;

Y_F = Q/l_T;

R1 = T - W;
R2 = D + H - T*X(4);
R3 = Y + Y_F + T*X(5);
R4 = mean(My) + M_yF + W*(h*X(4)-x_cg) - h*D;
R5 = mean(Mx) + M_xF + W*(h*X(5)-y_cg) + Y_F*h;
R6 = X(6) - mu*tan(X(4)) - (k_h*CT)/(2*sqrt(mu^2 + X(6)^2));

res = [R1;R2;R3;R4;R5;R6];

end

function [fx,fy,fz,mx,my,mz] = calc_hub_forces(mu,beta,beta_dot,beta_ddot,X,...
    rho,c,Cla,Cd0,Omega,R,e,m_blade,theta_tw,del_psi)

psi = 0:del_psi:2*pi;

fx = zeros(1,length(psi));
fy = zeros(1,length(psi));
fz = zeros(1,length(psi));
mx = zeros(1,length(psi));
my = zeros(1,length(psi));
mz = zeros(1,length(psi));

for i = 1:length(psi)

    theta = @(x) X(1) + theta_tw*(x-0) + X(2)*cos(psi(i)) + X(3)*sin(psi(i));

    uT = @(x) x + mu*sin(psi(i));
    uP = @(x) X(6)*cos(beta(i)) + x*beta_dot(i) + mu*cos(psi(i))*sin(beta(i));
    uR = mu*cos(psi(i));

    UT = @(x) uT(x)*Omega*R;
    UP = @(x) uP(x)*Omega*R;
    UR = uR*Omega*R;

    dFx_dr = @(x) 0.5*rho*c*Cla*(UP(x).*UT(x).*theta(x) ...
        - UP(x).^2 - (Cd0/Cla)*(UT(x).^2));

    dFz_dr = @(x) 0.5*rho*c*Cla*(UT(x).*UT(x).*theta(x) ...
        - UP(x).*UT(x));

    dFr_dr = @(x) -beta(i).*dFz_dr(x);

    dMx_dr = @(x) 0;

    Sx = R*gauss6(@(x) dFx_dr(x),0,1);
    Sz = R*gauss6(@(x) dFz_dr(x),0,1);

    Sr = R*gauss6(@(x) m_blade*(Omega^2)*(x*R) + dFr_dr(x),0,1);

    nf = (R^2)*gauss6(@(x) (x*R-e).*dFz_dr(x),0,1) ...
        - (R^2)*gauss6(@(x) m_blade*(Omega^2).*(x*R).*(x*R-e).*beta(i),0,1) ...
        - (R^2)*gauss6(@(x) m_blade*((x*R-e).^2).*beta_ddot(i)*(Omega^2),0,1);

    nl = (R^2)*gauss6(@(x) (x*R-e).*dFx_dr(x),0,1);

    nt = (R^2)*gauss6(@(x) dMx_dr(x),0,1);

    fx(i) = Sx;
    fy(i) = Sr;
    fz(i) = Sz;

    mx(i) = nf + e*Sz;
    my(i) = nt;
    mz(i) = (-nl + e*Sx);

end
end

%% Computing M_beta

function [beta_vec,beta_dot_vec,beta_ddot_vec] = blade_flap_only(mu,lambda,theta_0,theta_1c,theta_1s,...
    nu_beta,gamma,theta_tw,del_psi,n_revs)

uT = @(x,psi) x + mu*sin(psi);
uP = @(x,psi,beta,beta_dot) lambda*cos(beta) + mu*sin(beta).*cos(psi) + x.*beta_dot;
theta = @(x,psi) theta_0 + theta_tw*x + theta_1c*cos(psi) + theta_1s*sin(psi);

integrand_M_beta = @(x,psi,beta,beta_dot) ...
    0.5*x.*(uT(x,psi).*uT(x,psi).*theta(x,psi) - uP(x,psi,beta,beta_dot).*uT(x,psi));

M_beta = @(psi,beta,beta_dot) gauss6(@(x) integrand_M_beta(x,psi,beta,beta_dot),0,1);

[beta, beta_dot, beta_ddot] = Newmark(1,0,nu_beta^2,...
    @(psi,beta,beta_dot) gamma*M_beta(psi,beta,beta_dot),...
    del_psi,n_revs*2*pi,0,0);

%%  extract steady-state revolution
start_idx = round((n_revs-1)*2*pi/del_psi) + 1;
end_idx   = round(n_revs*2*pi/del_psi) + 1;

beta_vec      = beta(start_idx:end_idx);
beta_dot_vec  = beta_dot(start_idx:end_idx);
beta_ddot_vec = beta_ddot(start_idx:end_idx);

end

%% Newmark
function [X,Xdot,Xddot] = Newmark(M,C,K,f,dt,t_end,X0,V0)

beta=0.25; gamma=0.5;

t=0:dt:t_end; N=length(t);

X=zeros(1,N); Xdot=X; Xddot=X;

X(1)=X0; Xdot(1)=V0;
Xddot(1)=M\(f(t(1),X(1),Xdot(1))-C*Xdot(1)-K*X(1));

A=M+C*gamma*dt+K*(dt^2)*beta;

for i=1:N-1
    B=f(t(i),X(i),Xdot(i))-C*(Xdot(i)+dt*(1-gamma)*Xddot(i))...
      -K*(X(i)+dt*Xdot(i)+0.5*dt^2*(1-2*beta)*Xddot(i));

    Xddot(i+1)=A\B;
    Xdot(i+1)=Xdot(i)+dt*((1-gamma)*Xddot(i)+gamma*Xddot(i+1));
    X(i+1)=X(i)+dt*Xdot(i)+0.5*dt^2*((1-2*beta)*Xddot(i)+2*beta*Xddot(i+1));
end
end

%% Gauss quadrature 

function I = gauss6(f,a,b)

xi=[-0.932469514;-0.661209386;-0.23861918;
     0.23861918; 0.661209386; 0.932469514];

wi=[0.171324492;0.360761573;0.467913935;
    0.467913935;0.360761573;0.171324492];

n=10; h=(b-a)/n; I=0;

for i=1:n
    ai=a+(i-1)*h; bi=a+i*h;
    t=xi*(bi-ai)/2+(bi+ai)/2;
    I=I+sum(wi.*f(t))*(bi-ai)/2;
end

end