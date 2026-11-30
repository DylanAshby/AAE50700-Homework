%% PS10 (b.2) - Unaveraged J2 LPE propagation over 5 days
clear; clc; close all;

% Set LaTeX as default interpreter for all text
set(groot, 'defaultTextInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter', 'latex');
set(groot, 'defaultAxesTickLabelInterpreter', 'latex');
set(groot, 'defaultLineLineWidth', 1.5);
set(groot, 'defaultAxesFontSize', 20);
set(groot, 'defaultTextFontSize', 20);
set(groot, 'defaultLegendFontSize', 20);

% Define the plot colors
c = lines(7);
blue  = c(1,:);
green = c(5,:);
red   = 'r';

% Define the gravitational parameter, J2, and Earth's radius
mu = 398600;
J2 = 1.08263*(10^-3);
RE = 6378.137;

% Define the keplerian elements at t = 0 as [a e i O w M]
x0 = [6978; 0.01; pi/4; 0; 0; 0];

% Compute the Keplerian orbital period
a0 = x0(1);
T0 = 2*pi*sqrt((a0^3)/mu);

% Run the unaveraged simulation for 5 days and record computational cost
tf = 5*24*60*60;
tspan = 0:10:tf;
tol = 10^(-12);
opt = odeset('RelTol', tol, 'AbsTol', tol);
tic
solU = ode45(@(t,x) J2LPE(x, mu, J2, RE), [0 tf], x0, opt);
timeU = toc;
simtime = tspan';
x = deval(solU, tspan)';

% Time in days for plotting
tdays = simtime/(24*60*60);

% Remove the Keplerian drift from the mean anomaly
dM = x(:,6) - 2*pi*simtime/T0;

% Convert each state to Cartesian for the orbit plot
N = size(x,1);
xcart = zeros(N,6);
for k = 1:N
    xcart(k,:) = kep2cart(x(k,:)', mu)';
end

% Compute the Delaunay actions from the propagated elements
LD = sqrt(mu*x(:,1));
GD = LD.*sqrt(1 - x(:,2).^2);
HD = GD.*cos(x(:,3));

% Delaunay angles (l, g, h) = (M, w, O)
l = mod(x(:,6), 2*pi);
g = x(:,5);
h = x(:,4);

% Variation of the conserved momentum from its initial value
dHD = HD - HD(1);

% Average the osculating Delaunay actions over the first orbital period
idxT0 = simtime <= T0;
LDbar = mean(LD(idxT0));
GDbar = mean(GD(idxT0));
HDbar = mean(HD(idxT0));

% Convert the averaged actions to classical orbital elements
abar = (LDbar^2)/mu;
ebar = sqrt(1 - (GDbar/LDbar)^2);
ibar = acos(HDbar/GDbar);

% Averaged initial conditions with the same initial angles as (b.2)
x0avg = [abar; ebar; ibar; x0(4); x0(5); x0(6)];

% Run the averaged simulation for 5 days and record computational cost
tic
solA = ode45(@(t,x) J2LPEavg(x, mu, J2, RE), [0 tf], x0avg, opt);
timeA = toc;
xavg = deval(solA, tspan)';

% Remove the Keplerian drift from the averaged mean anomaly
dMavg = xavg(:,6) - 2*pi*simtime/T0;

% Delaunay initial conditions as [LD GD HD h g l] from the (b.2) elements
LD0 = sqrt(mu*x0(1));
GD0 = LD0*sqrt(1 - x0(2)^2);
HD0 = GD0*cos(x0(3));
x0D = [LD0; GD0; HD0; x0(4); x0(5); x0(6)];

% Run the Delaunay EOM simulation for 5 days
solD = ode45(@(t,x) J2Delaunay(x, mu, J2, RE), [0 tf], x0D, opt);
xD = deval(solD, tspan)';

% Absolute differences from the (b.3) Delaunay histories on the common time grid
dLD5 = abs(xD(:,1) - LD);
dGD5 = abs(xD(:,2) - GD);
dHD5 = abs(xD(:,3) - HD);
dh5  = abs(xD(:,4) - x(:,4));
dg5  = abs(xD(:,5) - x(:,5));
dl5  = abs(xD(:,6) - x(:,6));

% Plot 1: a, e, i time histories
figure
subplot(3,1,1)
plot(tdays, x(:,1), 'Color', blue)
ylabel('$a$ [km]')
title('Semi-major axis, eccentricity, and inclination time history')
grid on
xlim([tdays(1) tdays(end)])

subplot(3,1,2)
plot(tdays, x(:,2), 'Color', green)
ylabel('$e$ [-]')
grid on
xlim([tdays(1) tdays(end)])

subplot(3,1,3)
plot(tdays, rad2deg(x(:,3)), 'Color', red)
xlabel('Time [days]')
ylabel('$i$ [deg]')
grid on
xlim([tdays(1) tdays(end)])

% Plot 2: O, w, M - 2*pi*t/T0 time histories
figure
subplot(3,1,1)
plot(tdays, rad2deg(x(:,4)), 'Color', blue)
ylabel('$\Omega$ [deg]')
title('Angle time history')
grid on
xlim([tdays(1) tdays(end)])

subplot(3,1,2)
plot(tdays, rad2deg(x(:,5)), 'Color', green)
ylabel('$\omega$ [deg]')
grid on
xlim([tdays(1) tdays(end)])

subplot(3,1,3)
plot(tdays, rad2deg(dM), 'Color', red)
xlabel('Time [days]')
ylabel('$M-2\pi t/T_0$ [deg]')
grid on
xlim([tdays(1) tdays(end)])

% Plot 3: trajectory with Earth
figure
plot3(xcart(:,1), xcart(:,2), xcart(:,3), 'Color', blue)
axis equal
hold on
grid on

% Load Earth texture
earth_img = imread('2k_earth_daymap.jpg');
% Generate sphere geometry
earth_center = [0; 0; 0];
nsph = 3000;                    % resolution
[xs, ys, zs] = sphere(nsph);
xs = xs * RE + earth_center(1);
ys = ys * RE + earth_center(2);
zs = zs * RE + earth_center(3);
% Apply texture to surface
surf(xs, ys, zs, 'FaceColor', 'texturemap', 'CData', flipud(earth_img), 'EdgeColor', 'none');

xlabel('$x$ [km]')
ylabel('$y$ [km]')
zlabel('$z$ [km]')
title('J2 perturbed trajectory with Earth (5 days)')

% Plot 4: Delaunay action time histories
figure
subplot(3,1,1)
plot(tdays, LD, 'Color', blue)
ylabel('$L_D$ [km$^2$/s]')
title('Delaunay action time history')
grid on
xlim([tdays(1) tdays(end)])

subplot(3,1,2)
plot(tdays, GD, 'Color', green)
ylabel('$G_D$ [km$^2$/s]')
grid on
xlim([tdays(1) tdays(end)])

subplot(3,1,3)
plot(tdays, HD, 'Color', red)
xlabel('Time [days]')
ylabel('$H_D$ [km$^2$/s]')
grid on
xlim([tdays(1) tdays(end)])

% Plot 5: Delaunay angle time histories
figure
subplot(3,1,1)
plot(tdays, l, 'Color', blue)
ylabel('$l$ [rad]')
title('Delaunay angle time history')
grid on
xlim([tdays(1) tdays(end)])

subplot(3,1,2)
plot(tdays, g, 'Color', green)
ylabel('$g$ [rad]')
grid on
xlim([tdays(1) tdays(end)])

subplot(3,1,3)
plot(tdays, h, 'Color', red)
xlabel('Time [days]')
ylabel('$h$ [rad]')
grid on
xlim([tdays(1) tdays(end)])

% Plot 6: Variation of the conserved momentum H_D
figure
plot(tdays, dHD, 'Color', blue)
xlabel('Time [days]')
ylabel('$H_D(t)-H_D(0)$ [km$^2$/s]')
title('Variation of $H_D$')
grid on
xlim([tdays(1) tdays(end)])

% Plot 7: unaveraged vs averaged a, e, i time histories
figure
subplot(3,1,1)
plot(tdays, x(:,1), 'Color', blue)
hold on
plot(tdays, xavg(:,1), 'k--')
ylabel('$a$ [km]')
title('Unaveraged and averaged semi-major axis, eccentricity, and inclination')
legend('Unaveraged', 'Averaged', 'Location', 'best')
grid on
xlim([tdays(1) tdays(end)])

subplot(3,1,2)
plot(tdays, x(:,2), 'Color', green)
hold on
plot(tdays, xavg(:,2), 'k--')
ylabel('$e$ [-]')
legend('Unaveraged', 'Averaged', 'Location', 'best')
grid on
xlim([tdays(1) tdays(end)])

subplot(3,1,3)
plot(tdays, rad2deg(x(:,3)), 'Color', red)
hold on
plot(tdays, rad2deg(xavg(:,3)), 'k--')
xlabel('Time [days]')
ylabel('$i$ [deg]')
legend('Unaveraged', 'Averaged', 'Location', 'best')
grid on
xlim([tdays(1) tdays(end)])

% Plot 8: unaveraged vs averaged O, w, M - 2*pi*t/T0 time histories
figure
subplot(3,1,1)
plot(tdays, rad2deg(x(:,4)), 'Color', blue)
hold on
plot(tdays, rad2deg(xavg(:,4)), 'k--')
ylabel('$\Omega$ [deg]')
title('Unaveraged and averaged angle time history')
legend('Unaveraged', 'Averaged', 'Location', 'best')
grid on
xlim([tdays(1) tdays(end)])

subplot(3,1,2)
plot(tdays, rad2deg(x(:,5)), 'Color', green)
hold on
plot(tdays, rad2deg(xavg(:,5)), 'k--')
ylabel('$\omega$ [deg]')
legend('Unaveraged', 'Averaged', 'Location', 'southeast')
grid on
xlim([tdays(1) tdays(end)])

subplot(3,1,3)
plot(tdays, rad2deg(dM), 'Color', red)
hold on
plot(tdays, rad2deg(dMavg), 'k--')
xlabel('Time [days]')
ylabel('$M-2\pi t/T_0$ [deg]')
legend('Unaveraged', 'Averaged', 'Location', 'southeast')
grid on
xlim([tdays(1) tdays(end)])

% Plot 9: zoomed unaveraged vs averaged O, w, M - 2*pi*t/T0 time histories
tzoom = 2*T0/(24*60*60);
idxz = tdays <= tzoom;

figure
subplot(3,1,1)
plot(tdays(idxz), rad2deg(x(idxz,4)), 'Color', blue)
hold on
plot(tdays(idxz), rad2deg(xavg(idxz,4)), 'k--')
ylabel('$\Omega$ [deg]')
title('Unaveraged and averaged angle time history (first two orbits)')
legend('Unaveraged', 'Averaged', 'Location', 'best')
grid on
xlim([0 tzoom])

subplot(3,1,2)
plot(tdays(idxz), rad2deg(x(idxz,5)), 'Color', green)
hold on
plot(tdays(idxz), rad2deg(xavg(idxz,5)), 'k--')
ylabel('$\omega$ [deg]')
legend('Unaveraged', 'Averaged', 'Location', 'best')
grid on
xlim([0 tzoom])

subplot(3,1,3)
plot(tdays(idxz), rad2deg(dM(idxz)), 'Color', red)
hold on
plot(tdays(idxz), rad2deg(dMavg(idxz)), 'k--')
xlabel('Time [days]')
ylabel('$M-2\pi t/T_0$ [deg]')
legend('Unaveraged', 'Averaged', 'Location', 'best')
grid on
xlim([0 tzoom])

% Plot 10: absolute differences in the Delaunay actions
figure
subplot(3,1,1)
plot(tdays, dLD5, 'Color', blue)
ylabel('$|\Delta L_D|$ [km$^2$/s]')
title('Absolute difference in Delaunay actions between (b.5) and (b.3)')
grid on
xlim([tdays(1) tdays(end)])

subplot(3,1,2)
plot(tdays, dGD5, 'Color', green)
ylabel('$|\Delta G_D|$ [km$^2$/s]')
grid on
xlim([tdays(1) tdays(end)])

subplot(3,1,3)
plot(tdays, dHD5, 'Color', red)
xlabel('Time [days]')
ylabel('$|\Delta H_D|$ [km$^2$/s]')
grid on
xlim([tdays(1) tdays(end)])

% Plot 11: absolute differences in the Delaunay angles
figure
subplot(3,1,1)
plot(tdays, dl5, 'Color', blue)
ylabel('$|\Delta l|$ [rad]')
title('Absolute difference in Delaunay angles between (b.5) and (b.3)')
grid on
xlim([tdays(1) tdays(end)])

subplot(3,1,2)
plot(tdays, dg5, 'Color', green)
ylabel('$|\Delta g|$ [rad]')
grid on
xlim([tdays(1) tdays(end)])

subplot(3,1,3)
plot(tdays, dh5, 'Color', red)
xlabel('Time [days]')
ylabel('$|\Delta h|$ [rad]')
grid on
xlim([tdays(1) tdays(end)])

% Export figures to the report folder
outdir = fullfile('..', 'Report');
if ~exist(outdir, 'dir')
    mkdir(outdir);
end
exportgraphics(figure(1), fullfile(outdir, 'b2_aei.png'), 'Resolution', 300);
exportgraphics(figure(2), fullfile(outdir, 'b2_Owm.png'), 'Resolution', 300);
exportgraphics(figure(3), fullfile(outdir, 'b2_orbit.png'), 'Resolution', 300);
exportgraphics(figure(4), fullfile(outdir, 'b3_actions.png'), 'Resolution', 300);
exportgraphics(figure(5), fullfile(outdir, 'b3_angles.png'), 'Resolution', 300);
exportgraphics(figure(6), fullfile(outdir, 'b3_HD.png'), 'Resolution', 300);
exportgraphics(figure(7), fullfile(outdir, 'b4_aei.png'), 'Resolution', 300);
exportgraphics(figure(8), fullfile(outdir, 'b4_Owm.png'), 'Resolution', 300);
exportgraphics(figure(9), fullfile(outdir, 'b4_Owm_zoom.png'), 'Resolution', 300);
exportgraphics(figure(10), fullfile(outdir, 'b5_dactions.png'), 'Resolution', 300);
exportgraphics(figure(11), fullfile(outdir, 'b5_dangles.png'), 'Resolution', 300);

% Print results
fprintf('T0                  = %.6f s\n', T0);
fprintf('Number of orbits    = %.4f\n', tf/T0);
fprintf('a range             = [%.6f, %.6f] km\n', min(x(:,1)), max(x(:,1)));
fprintf('e range             = [%.6e, %.6e]\n', min(x(:,2)), max(x(:,2)));
fprintf('i range             = [%.6f, %.6f] deg\n', rad2deg(min(x(:,3))), rad2deg(max(x(:,3))));
fprintf('Final Omega         = %.6f deg\n', rad2deg(x(end,4)));
fprintf('Final w             = %.6f deg\n', rad2deg(x(end,5)));
fprintf('Final M - 2*pi*t/T0 = %.6f deg\n', rad2deg(dM(end)));
fprintf('H_D(0)              = %.10f km^2/s\n', HD(1));
fprintf('max|H_D - H_D(0)|   = %.6e km^2/s\n', max(abs(dHD)));
fprintf('Relative variation  = %.6e\n', max(abs(dHD))/abs(HD(1)));
fprintf('a bar               = %.6f km\n', abar);
fprintf('e bar               = %.6e\n', ebar);
fprintf('i bar               = %.6f deg\n', rad2deg(ibar));
fprintf('Final Omega avg     = %.6f deg\n', rad2deg(xavg(end,4)));
fprintf('Final w avg         = %.6f deg\n', rad2deg(xavg(end,5)));
fprintf('Final dM avg        = %.6f deg\n', rad2deg(dMavg(end)));
fprintf('Unaveraged time     = %.4f s\n', timeU);
fprintf('Averaged time       = %.4f s\n', timeA);
fprintf('Unaveraged steps    = %d\n', solU.stats.nsteps);
fprintf('Averaged steps      = %d\n', solA.stats.nsteps);
fprintf('Unaveraged failed   = %d\n', solU.stats.nfailed);
fprintf('Averaged failed     = %d\n', solA.stats.nfailed);
fprintf('Unaveraged f evals  = %d\n', solU.stats.nfevals);
fprintf('Averaged f evals    = %d\n', solA.stats.nfevals);
fprintf('max|dL_D|           = %.6e km^2/s\n', max(dLD5));
fprintf('max|dG_D|           = %.6e km^2/s\n', max(dGD5));
fprintf('max|dH_D|           = %.6e km^2/s\n', max(dHD5));
fprintf('max|dl|             = %.6e rad\n', max(dl5));
fprintf('max|dg|             = %.6e rad\n', max(dg5));
fprintf('max|dh|             = %.6e rad\n', max(dh5));