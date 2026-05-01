%% ═══════════════════════════════════════════════════════════════════════════
%  SCENARIO 3 — BODY-ONLY DETECTION COVERAGE: 9 GHz vs 50 GHz   (v2 — clean)


clear; clc; close all;

%% ---------------------------------------------------------------------------
%  1. SCENARIO 3 PATH AND TARGET SPEED
%% ---------------------------------------------------------------------------
target_speed = 60;                                                      % [m/s]
waypoints_x  = [2200, 1700, 1000,  300, -300, -600,  -200,  600,  1400];
waypoints_y  = [1800, 2200, 1800, 1100,  400, -300, -1100, -1700, -2100];

N_path       = 5000;
t_param_wp   = linspace(0, 1, length(waypoints_x));
t_param_fine = linspace(0, 1, N_path);
path_x       = spline(t_param_wp, waypoints_x, t_param_fine);
path_y       = spline(t_param_wp, waypoints_y, t_param_fine);

vx_path = zeros(1, N_path);
vy_path = zeros(1, N_path);
for i = 1:N_path
    if i == 1
        dxds = path_x(2)   - path_x(1);
        dyds = path_y(2)   - path_y(1);
    elseif i == N_path
        dxds = path_x(end) - path_x(end-1);
        dyds = path_y(end) - path_y(end-1);
    else
        dxds = path_x(i+1) - path_x(i-1);
        dyds = path_y(i+1) - path_y(i-1);
    end
    L = sqrt(dxds^2 + dyds^2);
    vx_path(i) = target_speed * dxds / L;
    vy_path(i) = target_speed * dyds / L;
end

ds        = sqrt(diff(path_x).^2 + diff(path_y).^2);
ds_full   = [ds(1), ds];
heading   = unwrap(atan2(vy_path, vx_path));
dheading  = [0, diff(heading)];
yaw_rate  = dheading ./ max(ds_full, 1e-3);                              % rad/m
a_lat     = target_speed^2 .* yaw_rate;                                  % m/s^2

%% ---------------------------------------------------------------------------
%  2. DRONE GEOMETRY / ATTITUDE  
%% ---------------------------------------------------------------------------
zt          = 250;       % drone altitude   [m]
hr          = 150;       % radar height     [m]
drone_mass  = 1.0;
g_accel     = 9.81;
rho_air     = 1.225;
Cd          = 0.8;
A_frontal   = (15.309/100)*(3.0/100) + 4*0.08*0.01 + 4*0.02*0.02;
Cd_A        = Cd * A_frontal;
max_pitch   = deg2rad(50);
max_roll    = deg2rad(60);

F_drag      = 0.5 * rho_air * target_speed^2 * Cd_A;
pitch_const = atan2(F_drag, drone_mass * g_accel);
pitch_const = min(pitch_const, max_pitch);

roll_path   = atan2(a_lat, g_accel);
roll_path   = max(min(roll_path, max_roll), -max_roll);

%% ---------------------------------------------------------------------------
%  3. LOAD CST BODY RCS
%% ---------------------------------------------------------------------------
file_9ghz  = 'drone_results_dbm2.txt';
file_50ghz = 'DRONE50GHZ.txt';
rcs_interp_9  = build_cst_interpolant(file_9ghz);
rcs_interp_50 = build_cst_interpolant(file_50ghz);

%% ---------------------------------------------------------------------------
%  4. RADAR PARAMETERS PER BAND 
%% ---------------------------------------------------------------------------
c        = 3e8;
Gamma    = -0.7;
tau      = 120e-9;
B        = 1/tau;
kB       = 1.38e-23;
T_sys    = 290;
Pn_W     = kB * T_sys * B;
Pn_dB    = 10*log10(Pn_W);

band(1).label = '9 GHz';
band(1).f     = 9e9;     band(1).Pt = 25e3;   band(1).Gdash = 1000;
band(1).D_az  = 4.0;     band(1).D_el = 0.3;

band(2).label = '50 GHz';
band(2).f     = 50e9;    band(2).Pt = 200e3;  band(2).Gdash = 1000;
band(2).D_az  = 0.5;     band(2).D_el = 0.1;

for b = 1:2
    band(b).lambda = c / band(b).f;
    band(b).k0     = 2*pi / band(b).lambda;
    band(b).De     = band(b).D_el / band(b).lambda;
end

%% ---------------------------------------------------------------------------
%  5. PATH SWEEP — RECEIVED POWER AT EACH POINT, BOTH FREQUENCIES
%% ---------------------------------------------------------------------------
R_slant  = zeros(1, N_path);
Pr_dB    = -200 * ones(2, N_path);

for i = 1:N_path
    xt = path_x(i);  yt = path_y(i);
    vx = vx_path(i); vy = vy_path(i);
    R_planar = sqrt(xt^2 + yt^2);
    if R_planar < 10, continue; end

    R = sqrt(R_planar^2 + (zt - hr)^2);
    R_slant(i) = R;
    elev_rad   = atan2((zt - hr), R_planar);
    los_world  = [xt; yt; (zt - hr)] / R;

    yaw   = atan2(vy, vx);
    pitch = pitch_const;
    roll  = roll_path(i);
    cy = cos(yaw);   sy = sin(yaw);
    cp = cos(pitch); sp = sin(pitch);
    cr = cos(roll);  sr = sin(roll);
    Rz = [ cy -sy 0;  sy cy 0;  0 0 1];
    Ry = [ cp 0 sp;   0  1 0; -sp 0 cp];
    Rx = [ 1 0 0;     0 cr -sr; 0 sr cr];
    los_body = (Rz * Ry * Rx).' * los_world;

    theta_body = acosd( max(min(los_body(3), 1), -1) );
    phi_body   = mod(atan2d(los_body(2), los_body(1)), 360);

    dd = sqrt(R_planar^2 + (zt - hr)^2);
    di = sqrt(R_planar^2 + (zt + hr)^2);

    for b = 1:2
        if b == 1
            sigma_now = rcs_interp_9 (theta_body, phi_body);
        else
            sigma_now = rcs_interp_50(theta_body, phi_body);
        end
        sigma_now = max(sigma_now, 1e-6);

        u_el     = pi * band(b).De * sin(elev_rad);
        g_el_amp = sinc_safe(u_el);
        G_el     = band(b).Gdash * g_el_amp^2;
        GtGr     = G_el^2;

        F4 = two_ray_F4(dd, di, band(b).k0, Gamma);

        Pr_W = (band(b).Pt * GtGr * band(b).lambda^2 * sigma_now) ...
               / ((4*pi)^3 * R^4) * F4;
        Pr_dB(b, i) = 10*log10(Pr_W);
    end
end

%% ---------------------------------------------------------------------------
%  6. RANGE BINNING — ONE CLEAN CURVE PER FREQUENCY

SNR_margin_dB = 0;
P_threshold   = Pn_dB + SNR_margin_dB;

valid     = R_slant > 0;
R_v       = R_slant(valid);
Pr9_v_dB  = Pr_dB(1, valid);
Pr50_v_dB = Pr_dB(2, valid);
Pr9_v_lin = 10.^(Pr9_v_dB  / 10);
Pr50_v_lin= 10.^(Pr50_v_dB / 10);

bin_width = 50;                                                          % [m]
R_max     = ceil(max(R_v)/bin_width)*bin_width;
edges     = 0:bin_width:R_max;
centers   = 0.5*(edges(1:end-1) + edges(2:end));
Nb        = numel(centers);

Pr9_mean   = nan(1, Nb);    Pr50_mean   = nan(1, Nb);
Pr9_env    = nan(1, Nb);    Pr50_env    = nan(1, Nb);
det_prob_9 = nan(1, Nb);    det_prob_50 = nan(1, Nb);
n_per_bin  = zeros(1, Nb);

for k = 1:Nb
    m = (R_v >= edges(k)) & (R_v < edges(k+1));
    n_per_bin(k) = sum(m);
    if n_per_bin(k) > 0
        Pr9_mean(k)    = 10*log10( mean(Pr9_v_lin (m)) );                % linear avg → dB
        Pr50_mean(k)   = 10*log10( mean(Pr50_v_lin(m)) );
        Pr9_env(k)     = max(Pr9_v_dB (m));                               % best-case envelope
        Pr50_env(k)    = max(Pr50_v_dB(m));
        det_prob_9(k)  = mean(Pr9_v_dB (m) >= P_threshold);
        det_prob_50(k) = mean(Pr50_v_dB(m) >= P_threshold);
    end
end

% Discard bins with too few samples (avoids spurious end-effects)
sparse_mask = n_per_bin < 5;
Pr9_mean (sparse_mask) = NaN;   Pr50_mean (sparse_mask) = NaN;
Pr9_env  (sparse_mask) = NaN;   Pr50_env  (sparse_mask) = NaN;
det_prob_9(sparse_mask)= NaN;   det_prob_50(sparse_mask)= NaN;

%% ---------------------------------------------------------------------------
%  7. PRACTICAL DETECTION RANGE (last bin where binned MEAN > threshold)
%% ---------------------------------------------------------------------------
maxR_9_mean  = 0;  i_last = find(Pr9_mean  >= P_threshold, 1, 'last');
if ~isempty(i_last),  maxR_9_mean  = edges(i_last+1);  end

maxR_50_mean = 0;  i_last = find(Pr50_mean >= P_threshold, 1, 'last');
if ~isempty(i_last),  maxR_50_mean = edges(i_last+1);  end

% Optimistic (envelope) detection range — printed only, not plotted
maxR_9_env  = 0;   i_last = find(Pr9_env  >= P_threshold, 1, 'last');
if ~isempty(i_last),  maxR_9_env  = edges(i_last+1);  end
maxR_50_env = 0;   i_last = find(Pr50_env >= P_threshold, 1, 'last');
if ~isempty(i_last),  maxR_50_env = edges(i_last+1);  end

%% ---------------------------------------------------------------------------
%  8. PUBLICATION-STYLE FIGURE
%% ---------------------------------------------------------------------------
col9   = [0.10 0.30 0.85];
col50  = [0.85 0.20 0.20];

y_high = max([Pr9_mean Pr50_mean], [], 'omitnan') + 5;
y_low  = P_threshold - 25;

figure('Color', 'w', 'Position', [100 100 1000 540]);
hold on; box on; grid on;

% --- Shaded bands where detection probability > 50 % within the bin -------
hi_9  = det_prob_9  > 0.5;
hi_50 = det_prob_50 > 0.5;
shade_y = [y_low y_low y_high y_high];
[s9_a, s9_b] = find_runs(hi_9);
for k = 1:numel(s9_a)
    x1 = edges(s9_a(k));   x2 = edges(s9_b(k)+1);
    fill([x1 x2 x2 x1], shade_y, col9, 'FaceAlpha', 0.10, ...
         'EdgeColor', 'none', 'HandleVisibility', 'off');
end
[s50_a, s50_b] = find_runs(hi_50);
for k = 1:numel(s50_a)
    x1 = edges(s50_a(k));  x2 = edges(s50_b(k)+1);
    fill([x1 x2 x2 x1], shade_y, col50, 'FaceAlpha', 0.10, ...
         'EdgeColor', 'none', 'HandleVisibility', 'off');
end

% --- Two main curves: range-binned mean received power -------------------
h1 = plot(centers, Pr9_mean,  '-', 'Color', col9 , 'LineWidth', 2.2);
h2 = plot(centers, Pr50_mean, '-', 'Color', col50, 'LineWidth', 2.2);

% --- Threshold line ------------------------------------------------------
h3 = yline(P_threshold, '--k');
           %sprintf('Noise Floor = %.1f dBW', P_threshold), ...
          % 'LineWidth', 1.2, ...
          % 'LabelHorizontalAlignment', 'left', ...
          % 'LabelVerticalAlignment',   'bottom');

% --- Practical maximum detection range markers ---------------------------

xlabel('Slant range from radar, R  [m]', 'FontWeight', 'bold');
ylabel('Received power P_r  [dBW]', 'FontWeight', 'bold');
title('Received Power vs Slant Range', 'FontWeight', 'bold');

legend([h1 h2 h3], { ...
    '9 GHz  ', ...
    '50 GHz ', ...
    'Noise floor '}, ...
    'Location', 'southwest');

xlim([0  R_max]);
ylim([y_low  y_high]);
set(gca, 'FontSize', 11, 'LineWidth', 1.0);

%% ---------------------------------------------------------------------------
%  9. CONSOLE SUMMARY
%% ---------------------------------------------------------------------------
fprintf('\n══════════════════════════════════════════════════════════════\n');
fprintf('  Scenario 3 — Body-only detection coverage  (binned analysis)\n');
fprintf('══════════════════════════════════════════════════════════════\n');
fprintf('  Path length        : %.1f m\n', sum(ds));
fprintf('  Drone speed        : %.1f m/s\n', target_speed);
fprintf('  Bin width          : %d m\n', bin_width);
fprintf('  Noise floor        : %.2f dBW\n', Pn_dB);
fprintf('  Detection threshold: %.2f dBW (Pn + %.0f dB)\n', P_threshold, SNR_margin_dB);
fprintf('  ──────────────────────────────────────────────────────────\n');
fprintf('  PRACTICAL detection range  (binned MEAN crosses threshold)\n');
fprintf('     9 GHz : %.0f m\n', maxR_9_mean);
fprintf('     50 GHz: %.0f m\n', maxR_50_mean);
fprintf('  OPTIMISTIC detection range (binned MAX crosses threshold)\n');
fprintf('     9 GHz : %.0f m\n', maxR_9_env);
fprintf('     50 GHz: %.0f m\n', maxR_50_env);
fprintf('══════════════════════════════════════════════════════════════\n');

%% ═══════════════════════════════════════════════════════════════════════════
%  HELPER FUNCTIONS
%% ═══════════════════════════════════════════════════════════════════════════
function F = build_cst_interpolant(filename)
    if ~isfile(filename)
        error(['CST data file "%s" not found in:\n  %s\n' ...
               'Place the file in the same folder as this script.'], ...
               filename, pwd);
    end
    opts = detectImportOptions(filename, 'FileType', 'text');
    opts.DataLines                 = [3, Inf];
    opts.VariableNamesLine         = 0;
    opts.Delimiter                 = {' ', '\t'};
    opts.ConsecutiveDelimitersRule = 'join';
    opts.ExtraColumnsRule          = 'ignore';
    raw = readmatrix(filename, opts);
    theta_cst = raw(:, 1);
    phi_cst   = raw(:, 2);
    rcs_dBsm  = raw(:, 3);
    rcs_m2    = 10.^(rcs_dBsm / 10);
    F = scatteredInterpolant(theta_cst, phi_cst, rcs_m2, 'linear', 'nearest');
end

function y = sinc_safe(u)
    y = ones(size(u));
    nz = abs(u) > 1e-9;
    y(nz) = sin(u(nz)) ./ u(nz);
end

function F4 = two_ray_F4(dd, di, k0, Gamma)
    Ed = (1 ./ dd) .* exp(-1j * k0 * dd);
    Ei = Gamma   .* (1 ./ di) .* exp(-1j * k0 * di);
    F  = abs(Ed + Ei) ./ abs(Ed);
    F4 = F.^4;
end

function [starts, ends] = find_runs(mask)
    mask = logical(mask(:)).';
    mask(isnan(mask)) = false;     %#ok<NASGU>
    d = diff([0 mask 0]);
    starts = find(d ==  1);
    ends   = find(d == -1) - 1;
end