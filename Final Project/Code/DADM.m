function xdot = DADM(x, mu, J2, R)
% DADM  Doubly-averaged third-body dynamics (Park et al. Eqs. 5-10)
%       with optional central-body J2. Fully nondimensional.
%
%   Units: length l*, time t* (perturber mean motion = 1,
%          central-body GM = mu)
%
%   State  x = [a; e; i; w; O; M]   (a nondim, angles in rad)
%
%   Inputs:
%     mu    mass ratio, central / (central + perturber)
%     J2    central-body J2 (0 for original DADM)
%     R     central-body radius (nondim)
%
%   Usage:
%     opts = odeset('RelTol',1e-12,'AbsTol',1e-12);
%     [t,x] = ode45(@(t,x) DADM(x,mu,J2,R), tspan, x0, opts);
a = x(1);  e = x(2);  i = x(3);  w = x(4);
n    = sqrt(mu / a^3);             % mean motion
K    = (1 - mu) / n;               % paper's reported numbers use 1 - mu = 1
beta = sqrt(1 - e^2);
% --- Third-body (original DADM) ---
adot = 0;
edot = (15/8)  * K * e * beta * sin(i)^2 * sin(2*w);
idot = -(15/16) * K * (e^2/beta) * sin(2*i) * sin(2*w);
wdot = (3/16)  * (K/beta) * ( (3 + 2*e^2 + 5*cos(2*i)) ...
                            + 5*(1 - 2*e^2 - cos(2*i))*cos(2*w) );
Odot = (3/8)   * (K/beta) * cos(i) * (5*e^2*cos(2*w) - 3*e^2 - 2);
Mdot = n;
% --- Central-body J2 (orbit-averaged) ---
if J2 ~= 0
    J = n * J2 * (R / a)^2;
    wdot = wdot + (3/4) * J * (5*cos(i)^2 - 1) / beta^4;
    Odot = Odot - (3/2) * J * cos(i) / beta^4;
    Mdot = Mdot + (3/4) * J * (3*cos(i)^2 - 1) / beta^3;
end
xdot = [adot; edot; idot; wdot; Odot; Mdot];
end