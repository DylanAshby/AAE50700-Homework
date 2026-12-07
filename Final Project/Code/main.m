% DADM_phase_Moon  Phase portraits (e cos w, e sin w) at C1 ~ 0.2728,
%                  original DADM vs DADM + central-body J2, with both Table 2 orbits.
%   Case 1: Moon, Park et al. reference orbit.
%   Case 2: Europa, same nondim initial conditions (same a) with Europa's mu, J2, R.
%   Case 3: Europa, same e, i, w with a changed so the mean motion n/N matches the Moon orbit.
clear; clc; close all

% ---------------- Moon / Earth (Park et al. Sec. 2.1) ----------------
lstar_Moon = 384747.99;                     % km
tstar_Moon = 375699.86;                     % s
nP_Moon    = 1 / tstar_Moon;                % Earth's rate about the Moon [rad/s]
mu_Moon    = 0.01215;
R_Moon     = 1737.4 / lstar_Moon;           % (verify value)
J2_Moon    = 2.033e-4;                      % (verify value)
a_Moon     = 14200 / lstar_Moon;

% ---------------- Europa / Jupiter (Scheeres et al. 2001, Table A1) ----------------
GM_Eur     = 3201;                          % km^3/s^2
GM_Jup     = 1.267e8;                       % km^3/s^2
nP_Eur     = 2*pi / (3.552*86400);          % Jupiter's rate about Europa [rad/s]
tstar_Eur  = 1 / nP_Eur;                    % s
lstar_Eur  = ((GM_Jup + GM_Eur) / nP_Eur^2)^(1/3);   % km
mu_Eur     = GM_Eur / (GM_Jup + GM_Eur);
R_Eur      = 1565 / lstar_Eur;
J2_Eur     = 1051.315 / 1565^2;             % J2*R^2 = 1051.315 km^2

% Case 2: same nondim a as the Moon orbit
a_Eur_a = a_Moon;
% Case 3: same n/N (orbits per perturber period) as the Moon orbit
n_Moon  = sqrt(mu_Moon / a_Moon^3);         % nondim mean motion = nu_S ~ 15.55
a_Eur_n = (mu_Eur / n_Moon^2)^(1/3);
fprintf('Europa (same a) a = %.1f km\n', a_Eur_a*lstar_Eur);
fprintf('Europa (same n) a = %.1f km\n', a_Eur_n*lstar_Eur);

% ---------------- Systems: {name, a, mu, J2, R} ----------------
systems = { 'Moon',            a_Moon,  mu_Moon, J2_Moon, R_Moon;
            'Europa (same a)', a_Eur_a, mu_Eur,  J2_Eur,  R_Eur;
            'Europa (same n)', a_Eur_n, mu_Eur,  J2_Eur,  R_Eur };
lstar_sys = [lstar_Moon, lstar_Eur, lstar_Eur];   % km, per system row
tstar_sys = [tstar_Moon, tstar_Eur, tstar_Eur];   % s, per system row
nSys = size(systems,1);

% ---------------- Table 2 initial conditions (all cases) ----------------
%            name         e0      i0 [deg]   line style
orbits = { 'Frozen',    0.5707, 50.5,      '-';
           'Librating', 0.6507, 46.5,      '--' };
w0 = pi/2;  O0 = 0;  M0 = pi;

C1 = (1 - orbits{1,2}^2) * cosd(orbits{1,3})^2;     % ~0.2728 (shared)

% ---------------- Settings ----------------
tspan = [0, 300];                           % nondim
tvecD = linspace(0, 600, 60001);            % nd, dense grid for T_L crossings
opts  = odeset('RelTol',1e-12,'AbsTol',1e-12);
e_sweep_max = 0.72;                         % outermost loop in Park et al. Fig. 1(c)

modelTag = {'DADM', 'DADM + J_2'};
sweepCol = {[0.75 0.75 0.75], [0.70 0.80 1.00]};   % light gray / light blue
orbitCol = {'k', 'b'};
frzMark  = {'r*', 'bo'};

% ---------------- Phase portraits ----------------
figure('Position',[50 100 1800 750])
for s = 1:nSys
    [sname, a, mu, J2body, R] = systems{s,:};
    J2_cases = [0, J2body];

    subplot(1,3,s); hold on; axis equal; grid on
    h = gobjects(0);  labels = {};

    for c = 1:2                             % models: no J2, J2
        J2 = J2_cases(c);

        % Frozen e at this C1 (w = 90 deg)
        f = @(e) wdot_C1(e, C1, a, mu, J2, R);
        efz = fzero(f, [1e-3, sqrt(1 - C1) - 1e-6]);

        % Background sweep along w = 90 deg at fixed C1
        for es = linspace(efz + 0.01, e_sweep_max, 12)
            is = acos(sqrt(C1 / (1 - es^2)));
            [~, x] = ode45(@(t,x) DADM(x,mu,J2,R), tspan, [a; es; is; w0; O0; M0], opts);
            plot(x(:,2).*cos(x(:,4)), x(:,2).*sin(x(:,4)), 'Color', sweepCol{c})
        end

        % Both Table 2 orbits under this model
        for r = 1:2
            [oname, e0, i0deg, ls] = orbits{r,:};
            [~, x] = ode45(@(t,x) DADM(x,mu,J2,R), tspan, ...
                           [a; e0; deg2rad(i0deg); w0; O0; M0], opts);
            AL = (max(x(:,2)) - min(x(:,2))) / 2;
            h(end+1) = plot(x(:,2).*cos(x(:,4)), x(:,2).*sin(x(:,4)), ...
                            [orbitCol{c} ls], 'LineWidth', 2); %#ok<SAGROW>
            labels{end+1} = sprintf('%s, %s (A_L = %.4f)', oname, modelTag{c}, AL); %#ok<SAGROW>
        end

        % Frozen point of this model
        h(end+1) = plot(0, efz, frzMark{c}, 'MarkerSize', 9, 'LineWidth', 1.5); %#ok<SAGROW>
        labels{end+1} = sprintf('%s frozen (e = %.5f)', modelTag{c}, efz); %#ok<SAGROW>
    end

    xlim([-0.35 0.35]); ylim([0 0.75])      % match Park Fig. 1(c)
    xlabel('e cos\omega'); ylabel('e sin\omega')
    title(sprintf('%s, a = %.0f km, C_1 = %.4f', sname, a*lstar_sys(s), C1))
    legend(h, labels, 'Location', 'southoutside', 'NumColumns', 2)
end

% ---------------- Orbit plots: EOF (inertial) and MRF (rotating) ----------------
% One figure per system; frozen orbit under DADM + J2, EOF (left) and MRF (right).
% Span matches Park et al. Fig. 1(a,b): 3 months.
tdur      = [90, 365]*86400/tstar_Moon;     % nd (same nd span used for Europa)
frames    = {'EOF (inertial)', 'MRF (rotating)'};
shadowCol = [0.6 0.6 0.6 0.15];             % RGB + alpha
lineCol   = {[0 0 0 0.25], [0 0 1 0.25]};   % RGB + alpha (DADM, DADM + J2)

for s = 1:nSys
    [sname, a, mu, J2body, R] = systems{s,:};
    J2_cases = [0, J2body];
    nS = sqrt(mu/a^3);                      % nd mean motion, for sampling density

    % for c = 1:2
    for c = 2                               % DADM + J2 only
        J2 = J2_cases(c);
        figure('Position',[100 100 1300 600])

        % for r = 1:2
        for r = 1                           % frozen orbit only
            [oname, e0, i0deg] = orbits{r,1:3};
            tvec = linspace(0, tdur(r), ceil(100*tdur(r)*nS/(2*pi)));   % ~100 pts/rev
            [t, x] = ode45(@(t,x) DADM(x,mu,J2,R), tvec, ...
                           [a; e0; deg2rad(i0deg); w0; O0; M0], opts);

            % Mean elements -> body-centered position in the EOF [km]
            % DADM state is [a e i w O M]; kep2cart wants [a e i O w M]
            rE = zeros(3, length(t));
            for k = 1:length(t)
                xc = kep2cart([x(k,1:3)'; x(k,5); x(k,4); mod(x(k,6),2*pi)], mu);
                rE(:,k) = xc(1:3)*lstar_sys(s);
            end

            % EOF -> MRF: rotate about z at the perturber's rate (n_E = 1 in nd time)
            rR = [ cos(t').*rE(1,:) + sin(t').*rE(2,:);
                  -sin(t').*rE(1,:) + cos(t').*rE(2,:);
                   rE(3,:) ];

            rr = {rE, rR};
            for f = 1:2
                P   = rr{f};
                lo  = min(P,[],2);  hi = max(P,[],2);
                pad = 0.1*max(hi - lo);
                lo  = lo - pad;     hi = hi + pad;
                N   = size(P,2);

                subplot(1,2,f); hold on; grid on; box on
                % Shadows on the floor and the two back walls
                plot3(P(1,:), P(2,:), lo(3)*ones(1,N), 'Color', shadowCol, 'LineWidth', 0.5)
                plot3(P(1,:), hi(2)*ones(1,N), P(3,:), 'Color', shadowCol, 'LineWidth', 0.5)
                plot3(hi(1)*ones(1,N), P(2,:), P(3,:), 'Color', shadowCol, 'LineWidth', 0.5)
                % Orbit and central body
                plot3(P(1,:), P(2,:), P(3,:), 'Color', lineCol{c}, 'LineWidth', 0.5)
                plot3(0, 0, 0, 'k.', 'MarkerSize', 20)

                xlim([lo(1) hi(1)]); ylim([lo(2) hi(2)]); zlim([lo(3) hi(3)])
                daspect([1 1 1]); view(3)
                xlabel('x [km]'); ylabel('y [km]'); zlabel('z [km]')
                title(sprintf('%s: %s', oname, frames{f}))
            end
        end
        sgtitle(sprintf('%s, a = %.0f km, %s', sname, a*lstar_sys(s), modelTag{c}))
    end
end

% ---------------- Table 1: reproduction of Park et al. Table 2 (Moon, DADM) ----------------
% nu_S = mean dM/dt, nu_M = 1 - mean dO/dt (nodal rate seen in the rotating frame),
% nu_L from upward crossings of w = 90 deg; rates averaged over whole libration periods.
[sname, a, mu, ~, R] = systems{1,:};
fprintf('\nTable 1: Park et al. Table 2 reproduction (%s, DADM)\n', sname)
fprintf('%-10s %8s %7s %7s %6s %8s %8s %16s %16s %17s %7s\n', 'Orbit', 'a [km]', 'e', ...
        'i [deg]', 'w', 'C1', 'C2', 'nu_S (T_S)', 'nu_M (T_M)', 'nu_L (T_L)', 'A_L')
for r = 1:2
    [oname, e0, i0deg] = orbits{r,1:3};
    x0 = [a; e0; deg2rad(i0deg); w0; O0; M0];
    [t, x] = ode45(@(t,x) DADM(x,mu,0,R), tvecD, x0, opts);

    C1r = (1 - e0^2)*cosd(i0deg)^2;
    C2r = e0^2*(2/5 - sind(i0deg)^2*sin(w0)^2);

    % Libration period from upward crossings of w = 90 deg
    d   = x(:,4) - pi/2;
    idx = find(d(1:end-1) < 0 & d(2:end) >= 0);
    tc  = t(idx) - d(idx).*(t(idx+1) - t(idx))./(d(idx+1) - d(idx));
    if r == 2 && numel(tc) >= 2
        TL = mean(diff(tc));  nuL = 2*pi/TL;  t1 = tc(1);  t2 = tc(end);
    else
        TL = NaN;  nuL = NaN;  t1 = t(1);  t2 = t(end);   % frozen: nu_L undefined
    end

    % Mean rates over [t1, t2]
    nuS = (interp1(t, x(:,6), t2) - interp1(t, x(:,6), t1)) / (t2 - t1);
    nuM = 1 - (interp1(t, x(:,5), t2) - interp1(t, x(:,5), t1)) / (t2 - t1);
    AL  = (max(x(:,2)) - min(x(:,2))) / 2;

    TS_d = 2*pi/nuS*tstar_sys(1)/86400;
    TM_d = 2*pi/nuM*tstar_sys(1)/86400;
    if isnan(nuL)
        Lstr = '-';
    else
        Lstr = sprintf('%.3f (%.1f d)', nuL, TL*tstar_sys(1)/86400);
    end
    fprintf('%-10s %8.0f %7.4f %7.2f %6.1f %8.4f %8.4f %16s %16s %17s %7.3f\n', oname, ...
            a*lstar_sys(1), e0, i0deg, rad2deg(w0), C1r, C2r, ...
            sprintf('%.2f (%.2f d)', nuS, TS_d), sprintf('%.3f (%.1f d)', nuM, TM_d), Lstr, AL)
end
fprintf('%-10s %8s %7s %7s %6s %8s %8s %16s %16s %17s %7s\n', 'Park (fr.)', '14200', '0.5707', ...
        '50.50', '90.0', '0.2728', '-0.0636', '15.55 (1.76 d)', '1.086 (25.2 d)', '-', '0')
fprintf('%-10s %8s %7s %7s %6s %8s %8s %16s %16s %17s %7s\n', 'Park (lib)', '14200', '0.6507', ...
        '46.50', '90.0', '0.2728', '-0.0537', '-', '1.083 (25.2 d)', '0.157 (173.8 d)', '0.096')

% ---------------- Table 2: effect of J2 on the reference frozen orbit ----------------
% For each system: eps, frozen e without/with J2, A_L that the ORIGINAL frozen orbit
% acquires in the J2-extended DADM, perilune, and the libration period T_L of the
% Table 2 librating orbit (no J2), in perturber periods and in days.
[~, e0, i0deg] = orbits{1,1:3};             % frozen orbit (Table 2)
[~, eL, iLdeg] = orbits{2,1:3};             % librating orbit (Table 2)
tspan_AL = [0, 600];                        % nd, several libration periods

fprintf('\nTable 2: effect of J2 on the reference frozen orbit\n')
fprintf('%-16s %9s %10s %10s %10s %10s %10s %10s %10s %s\n', 'System', 'a [km]', ...
        'eps', 'e_fz', 'e_fz,J2', 'A_L', 'rp [km]', 'T_L [P]', 'T_L [d]', 'Verdict')
for s = 1:nSys
    [sname, a, mu, J2, R] = systems{s,:};

    eps = mu*J2*R^2 / ((1 - mu)*a^5);       % n_E = 1 in nd units

    efz   = fzero(@(e) wdot_C1(e, C1, a, mu, 0,  R), [1e-3, sqrt(1 - C1) - 1e-6]);
    efzJ2 = fzero(@(e) wdot_C1(e, C1, a, mu, J2, R), [1e-3, sqrt(1 - C1) - 1e-6]);

    % A_L of the original frozen orbit under J2
    [~, x] = ode45(@(t,x) DADM(x,mu,J2,R), tspan_AL, ...
                   [a; e0; deg2rad(i0deg); w0; O0; M0], opts);
    AL = (max(x(:,2)) - min(x(:,2))) / 2;

    % T_L of the librating orbit (no J2): time between upward crossings of w = 90 deg
    [t, x] = ode45(@(t,x) DADM(x,mu,0,R), tvecD, ...
                   [a; eL; deg2rad(iLdeg); w0; O0; M0], opts);
    d   = x(:,4) - pi/2;
    idx = find(d(1:end-1) < 0 & d(2:end) >= 0);
    tc  = t(idx) - d(idx).*(t(idx+1) - t(idx))./(d(idx+1) - d(idx));
    TL   = mean(diff(tc));                  % nd
    TL_P = TL/(2*pi);                       % perturber orbital periods
    TL_d = TL*tstar_sys(s)/86400;           % days

    rp = a*(1 - e0)*lstar_sys(s);           % perilune radius [km]

    if AL < 1e-3
        verdict = 'negligible';
    elseif AL < 1e-2
        verdict = 'small';
    else
        verdict = 'significant';
    end

    fprintf('%-16s %9.0f %10.2e %10.5f %10.5f %10.2e %10.0f %10.3f %10.1f %s\n', ...
            sname, a*lstar_sys(s), eps, efz, efzJ2, AL, rp, TL_P, TL_d, verdict)
end

% ---------------- Table 3: A_L approximation vs spectral (FFT) value ----------------
% Librating Table 2 orbit, both models, all systems. FFT window = exactly nCyc libration
% periods, so the nu_L peak falls on a bin; its amplitude is Park's definition of A_L.
nCyc = 50;                                  % libration periods per window
Nfft = 2^15;                                % samples per window

fprintf('\nTable 3: A_L approximation vs spectral value (librating orbit)\n')
fprintf('%-16s %-11s %10s %14s %12s %10s\n', 'System', 'Model', 'nu_L', 'A_L (approx)', ...
        'A_L (FFT)', 'diff [%]')
for s = 1:nSys
    [sname, a, mu, J2body, R] = systems{s,:};
    J2_cases = [0, J2body];

    for c = 1:2
        J2 = J2_cases(c);
        x0 = [a; eL; deg2rad(iLdeg); w0; O0; M0];

        % T_L from upward crossings of w = 90 deg
        [t, x] = ode45(@(t,x) DADM(x,mu,J2,R), tvecD, x0, opts);
        d   = x(:,4) - pi/2;
        idx = find(d(1:end-1) < 0 & d(2:end) >= 0);
        tc  = t(idx) - d(idx).*(t(idx+1) - t(idx))./(d(idx+1) - d(idx));
        TL  = mean(diff(tc));               % nd

        % Uniform samples over exactly nCyc libration periods
        tvec = linspace(0, nCyc*TL, Nfft + 1);  tvec(end) = [];
        [~, x] = ode45(@(t,x) DADM(x,mu,J2,R), tvec, x0, opts);
        e = x(:,2) - mean(x(:,2));

        % Single-sided amplitude at nu_L (bin nCyc, +1 for MATLAB indexing)
        X      = fft(e);
        AL_fft = 2*abs(X(nCyc + 1))/Nfft;
        AL_app = (max(x(:,2)) - min(x(:,2))) / 2;

        fprintf('%-16s %-11s %10.4f %14.5f %12.5f %10.2f\n', sname, modelTag{c}, ...
                2*pi/TL, AL_app, AL_fft, 100*(AL_app - AL_fft)/AL_fft)
    end
end

% ------------------------------------------------------------------------
function wd = wdot_C1(e, C1, a, mu, J2, R)
% omega-rate at w = 90 deg with i set from C1
    i  = acos(sqrt(C1 / (1 - e^2)));
    xd = DADM([a; e; i; pi/2; 0; 0], mu, J2, R);
    wd = xd(4);
end