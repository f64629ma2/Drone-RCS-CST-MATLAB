%% ═══════════════════════════════════════════════════════════════════════════
%  CST RCS SIMULATION — DRONE RADAR DETECTABILITY
%% ═══════════════════════════════════════════════════════════════════════════

clear; clc; close all;

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 1 — LOAD CST RCS DATA

fprintf('══════════════════════════════════════════════════════════════\n');
fprintf('  LOADING CST RCS DATA\n');
fprintf('══════════════════════════════════════════════════════════════\n');

cst_filename = 'drone_results_dbm2.txt';

if ~isfile(cst_filename)
    error(['CST data file "%s" not found in:\n  %s\n' ...
           'Place the file in the same folder as this script.'], ...
           cst_filename, pwd);
end

opts = detectImportOptions(cst_filename, 'FileType', 'text');
opts.DataLines              = [3, Inf];   % skip two header lines
opts.VariableNamesLine      = 0;
opts.Delimiter              = {' ', '\t'};
opts.ConsecutiveDelimitersRule = 'join';
opts.ExtraColumnsRule       = 'ignore';
raw_data = readmatrix(cst_filename, opts);

theta_cst_raw = raw_data(:, 1);   % polar angle     [deg]
phi_cst_raw   = raw_data(:, 2);   % azimuthal angle [deg]
rcs_dBsm      = raw_data(:, 3);   % RCS             [dBsm]
rcs_m2        = 10.^(rcs_dBsm / 10);  % convert to m²

fprintf('  File   : %s\n', cst_filename);
fprintf('  Points : %d\n', length(theta_cst_raw));
fprintf('  Theta  : %.1f° to %.1f°\n', min(theta_cst_raw), max(theta_cst_raw));
fprintf('  Phi    : %.1f° to %.1f°\n', min(phi_cst_raw),   max(phi_cst_raw));
fprintf('  RCS    : %.2f to %.2f dBsm  |  Max = %.4f m²\n\n', ...
        min(rcs_dBsm), max(rcs_dBsm), max(rcs_m2));

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 2 — BUILD 2-D RCS INTERPOLANT
%  ───────────────────────────────────────────────────────────────────────────

rcs_interp = scatteredInterpolant(theta_cst_raw, phi_cst_raw, rcs_m2, ...
                                   'linear', 'nearest');

fprintf('  Interpolant built (linear / nearest-edge)  ✓\n\n');

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 3 — RADAR SYSTEM PARAMETERS
%  ───────────────────────────────────────────────────────────────────────────
%
fprintf('══════════════════════════════════════════════════════════════\n');
fprintf('  RADAR & SCENARIO PARAMETERS\n');
fprintf('══════════════════════════════════════════════════════════════\n');

% Geometry
hr       = 150;    % [m]   radar antenna height above ground
zt_start = 250;    % [m]   drone altitude (constant)

% Transmitter
Pt       = 25e3;   % [W]   peak transmitted power

% Waveform / frequency
f        = 9e9;    % [Hz]  carrier frequency (X-band)
c        = 3e8;    % [m/s] speed of light
lambda   = c / f;  % [m]   wavelength
k0       = 2*pi / lambda;   % [rad/m] wavenumber

% Antenna (sinc-squared pattern approximation)
Gdash    = 1000;   % [-]   peak antenna gain (linear)
D_az     = 4.0;    % [m]   azimuth aperture
D_el     = 0.3;    % [m]   elevation aperture
Da       = D_az / lambda;   % normalised azimuth aperture
De       = D_el / lambda;   % normalised elevation aperture

% Two-ray ground reflection coefficient
Gamma    = -0.7;   % [-]   flat-Earth reflection coefficient (magnitude < 1)

% Receiver noise
tau      = 120e-9;          % [s]   pulse width
B        = 1 / tau;         % [Hz]  matched-filter bandwidth
kB       = 1.38e-23;        % [J/K] Boltzmann constant
T_sys    = 290;             % [K]   system noise temperature
Pn       = kB * T_sys * B;  % [W]   thermal noise power
Pn_dB    = 10*log10(Pn);    % [dBW]

fprintf('  Frequency    : %.1f GHz  |  Lambda : %.4f m\n', f/1e9, lambda);
fprintf('  Pt           : %.0f kW   |  Gain   : %.0f (linear)\n', Pt/1e3, Gdash);
fprintf('  Noise floor  : %.2f dBW\n', Pn_dB);
fprintf('  Radar height : %d m    |  Drone alt : %d m\n\n', hr, zt_start);

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 4 — DRONE PHYSICAL PARAMETERS (for attitude model)
%  ───────────────────────────────────────────────────────────────────────────
drone_mass        = 1.0;     % [kg]
g_accel           = 9.81;    % [m/s²]
Cd                = 0.8;     % [-]   drag coefficient (bluff body)
A_frontal         = 0.15309 * 0.03;   % [m²]  breadth × height (from CAD)

Cd_A              = Cd * A_frontal;   % [m²]  drag area product

max_pitch_rad     = deg2rad(50);  % physical cap (multirotor cannot exceed ~50° nose-down)
max_roll_rad      = deg2rad(60);  % physical cap

rho_air           = 1.225;        % [kg/m³]  air density at sea level

fprintf('  Drone mass   : %.1f kg  |  Cd×A : %.5f m²\n\n', drone_mass, Cd_A);

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 5 — FLIGHT PATH (spline through waypoints)
%  ───────────────────────────────────────────────────────────────────────────

target_speed = 40;    % [m/s]   constant cruise speed

%  Waypoints in world frame (X = East, Y = North) [m]
waypoints_x  = [1000,  800,  400,    0, -300, -600, -400, -200, -500, -800, -3000];
waypoints_y  = [1000, 1400, 1600, 1200,  800,  500,  200, -200, -600, -800, -2000];

N_path       = 5000;                          % path resolution points
t_wp         = linspace(0, 1, length(waypoints_x));
t_fine       = linspace(0, 1, N_path);

path_x = spline(t_wp, waypoints_x, t_fine);  % [m] X positions along path
path_y = spline(t_wp, waypoints_y, t_fine);  % [m] Y positions along path

% Arc-length parameterisation
ds_path           = sqrt(diff(path_x).^2 + diff(path_y).^2);
s_cumulative      = [0, cumsum(ds_path)];
total_path_length = s_cumulative(end);        % [m]
trajectory_time   = total_path_length / target_speed;  % [s]

% Velocity direction unit vectors at each path point (central differences)
vx_path = zeros(1, N_path);
vy_path = zeros(1, N_path);
for i = 1:N_path
    if i == 1
        dx = path_x(2)   - path_x(1);     dy = path_y(2)   - path_y(1);
    elseif i == N_path
        dx = path_x(end) - path_x(end-1); dy = path_y(end) - path_y(end-1);
    else
        dx = path_x(i+1) - path_x(i-1);   dy = path_y(i+1) - path_y(i-1);
    end
    tl = sqrt(dx^2 + dy^2) + eps;
    vx_path(i) = target_speed * dx / tl;
    vy_path(i) = target_speed * dy / tl;
end

fprintf('══════════════════════════════════════════════════════════════\n');
fprintf('  FLIGHT PATH\n');
fprintf('══════════════════════════════════════════════════════════════\n');
fprintf('  Start : (%.0f, %.0f) m\n', path_x(1), path_y(1));
fprintf('  End   : (%.0f, %.0f) m\n', path_x(end), path_y(end));
fprintf('  Length: %.1f m  |  Speed: %.0f m/s  |  Time: %.2f s\n\n', ...
        total_path_length, target_speed, trajectory_time);

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 6 — ATTITUDE ANGLES ALONG PATH
%  ───────────────────────────────────────────────────────────────────────────
%
ax_path    = zeros(1, N_path);
ay_path    = zeros(1, N_path);

for i = 2:N_path-1
    % local time step along path
    dt_local = ds_path(i) / (target_speed + eps);
    ax_path(i) = (vx_path(i+1) - vx_path(i-1)) / (2 * dt_local);
    ay_path(i) = (vy_path(i+1) - vy_path(i-1)) / (2 * dt_local);
end
ax_path(1) = ax_path(2);    ax_path(end) = ax_path(end-1);
ay_path(1) = ay_path(2);    ay_path(end) = ay_path(end-1);

pitch_path = zeros(1, N_path);   % [rad]  nose-down is NEGATIVE
roll_path  = zeros(1, N_path);   % [rad]  right-bank is POSITIVE

for i = 1:N_path
    spd = sqrt(vx_path(i)^2 + vy_path(i)^2);
    if spd < 0.1, continue; end

    % Unit forward vector in horizontal plane
    ux = vx_path(i) / spd;
    uy = vy_path(i) / spd;

    % Pitch: from aerodynamic drag at current speed
    F_drag         = 0.5 * rho_air * spd^2 * Cd_A;
    pitch_raw      = -atan2(F_drag, drone_mass * g_accel);   % nose-down => negative
    pitch_path(i)  = max(pitch_raw, -max_pitch_rad);          % apply physical cap

    % Roll: from lateral centripetal acceleration
    %       a_lateral = component of acceleration perpendicular to forward direction
    a_lat          = -ax_path(i)*uy + ay_path(i)*ux;   % positive = left turn
    roll_raw       = atan2(a_lat, g_accel);
    roll_path(i)   = max(-max_roll_rad, min(max_roll_rad, roll_raw));
end

% Smooth roll to reflect finite airframe rotational inertia (~0.3 s lag)
roll_path = movmean(roll_path, 15);
roll_path = max(-max_roll_rad, min(max_roll_rad, roll_path));

fprintf('  Pitch range : %.1f° to %.1f°  (mean %.1f°)\n', ...
        rad2deg(min(pitch_path)), rad2deg(max(pitch_path)), rad2deg(mean(pitch_path)));
fprintf('  Roll  range : %.1f° to %.1f°  (mean |roll| %.1f°)\n\n', ...
        rad2deg(min(roll_path)),  rad2deg(max(roll_path)),  rad2deg(mean(abs(roll_path))));

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 7 — RADAR SCAN PARAMETERS
%  ───────────────────────────────────────────────────────────────────────────

rotation_rpm    = 20;                       % [rev/min]
rotation_period = 60 / rotation_rpm;        % [s]
rotation_rate   = 360 / rotation_period;    % [°/s]

Rmax = 4000;   % [m]  PPI display radius
Nr   = 400;    Nr_w = 3;   % range bins; smear half-width (bins)
Nth  = 1440;              % azimuth bins (0.25° resolution)

R_vec  = linspace(0, Rmax, Nr);
RA_vec = linspace(0, 360, Nth);

[RA_grid, R_grid] = meshgrid(RA_vec, R_vec);
X_grid = R_grid .* sind(RA_grid);
Y_grid = R_grid .* cosd(RA_grid);

Pr_display_dB = Pn_dB * ones(Nr, Nth);   % initialise PPI at noise floor

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 8 — PPI LOOP (radar sweep × target position)
%  ───────────────────────────────────────────────────────────────────────────
num_rotations  = ceil(trajectory_time / rotation_period);
total_sim_time = num_rotations * rotation_period;

dt_ppi   = (360/Nth / rotation_rate) / 2;   % half azimuth-bin dwell time
time_vec = 0 : dt_ppi : total_sim_time;

detect_log = [];

fprintf('══════════════════════════════════════════════════════════════\n');
fprintf('  RUNNING PPI SIMULATION  (%d steps)\n', length(time_vec));
fprintf('══════════════════════════════════════════════════════════════\n');

for step = 1:length(time_vec)

    t_c = time_vec(step);

    [xt, yt, vx_n, vy_n, sigma_now, ~, ~, in_fl, ~, ~] = ...
        get_state_att(t_c, target_speed, ...
                      path_x, path_y, vx_path, vy_path, ...
                      pitch_path, roll_path, ...
                      s_cumulative, N_path, total_path_length, ...
                      zt_start, hr, rcs_interp);

    R_pl = sqrt(xt^2 + yt^2);
    if R_pl < 10, continue; end

    % Slant range and elevation to target
    dz       = zt_start - hr;
    R_sl     = sqrt(R_pl^2 + dz^2);
    elev_deg = atand(dz / R_pl);

    % Radial velocity and Doppler
    lx = xt/R_pl;  ly = yt/R_pl;
    cos_theta_v = max(-1, min(1, (vx_n*lx + vy_n*ly) / target_speed));
    v_radial    = target_speed * cos_theta_v;
    f_doppler   = -(2/lambda) * v_radial;

    % Antenna beam check — skip if target outside ±90° of main beam
    ant_az  = mod(rotation_rate * t_c, 360);
    tgt_az  = mod(atan2d(xt, yt), 360);
    delta_az = mod(ant_az - tgt_az + 180, 360) - 180;
    if abs(delta_az) > 90, continue; end

    % Antenna gain — sinc² (azimuth) × sinc² (elevation)
    u_az = pi * Da * sind(delta_az);
    g_az = (abs(u_az) < 1e-9) + (abs(u_az) >= 1e-9) * (sin(u_az)/u_az)^2;
    if g_az < 1e-12, continue; end

    u_el = pi * De * sind(elev_deg);
    g_el = (abs(u_el) < 1e-9) + (abs(u_el) >= 1e-9) * (sin(u_el)/u_el)^2;

    G_total = Gdash * g_az * g_el;

    % Two-ray propagation factor (flat-Earth model)
    dd   = sqrt(R_pl^2 + (zt_start - hr)^2);
    di   = sqrt(R_pl^2 + (zt_start + hr)^2);
    Ed   = (1/dd) * exp(-1j*k0*dd);
    Ei   = Gamma * (1/di) * exp(-1j*k0*di);
    Fp4  = (abs(Ed + Ei) / abs(Ed))^4;

    % Radar range equation
    %   P_r = (P_t * G² * λ² * σ * F⁴) / ((4π)³ * R⁴)
    Pr    = (Pt * G_total^2 * lambda^2 * sigma_now * Fp4) / ((4*pi)^3 * R_sl^4);
    Pr_dB = max(10*log10(Pr + eps), Pn_dB);

    % Paint on PPI grid
    [~, ia] = min(abs(RA_vec - ant_az));
    [~, ir] = min(abs(R_vec  - R_pl));
    ri = max(1, ir-Nr_w) : min(Nr, ir+Nr_w);
    Pr_display_dB(ri, ia) = max(Pr_display_dB(ri, ia), Pr_dB);

    % Log detections (SNR > 3 dB)
    if in_fl && Pr_dB > Pn_dB + 3
        detect_log(end+1, :) = [t_c, xt, yt, R_sl, v_radial, f_doppler, ...
                                  Pr_dB, sigma_now, 10*log10(sigma_now)];
    end
end

fprintf('  PPI complete.  Detections logged: %d\n\n', size(detect_log,1));

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 9 — FULL TIME-AXIS: DOPPLER, POWER, RCS
%  ───────────────────────────────────────────────────────────────────────────

dt_full  = trajectory_time / (N_path - 1);
t_full   = 0 : dt_full : total_sim_time;
N_full   = length(t_full);

fd_full    = zeros(1, N_full);
Pr_full_dB = zeros(1, N_full);
Pr_full_W  = zeros(1, N_full);
sigma_full = zeros(1, N_full);
theta_log  = zeros(1, N_full);
phi_log    = zeros(1, N_full);
px_log     = zeros(1, N_full);
py_log     = zeros(1, N_full);
pitch_log  = zeros(1, N_full);
roll_log   = zeros(1, N_full);

fprintf('  Computing full time-axis (Doppler + Power + RCS)...\n');

for i = 1:N_full

    [xt_i, yt_i, vx_i, vy_i, sig_i, th_i, ph_i, ~, pit_i, rol_i] = ...
        get_state_att(t_full(i), target_speed, ...
                      path_x, path_y, vx_path, vy_path, ...
                      pitch_path, roll_path, ...
                      s_cumulative, N_path, total_path_length, ...
                      zt_start, hr, rcs_interp);

    sigma_full(i) = sig_i;
    theta_log(i)  = th_i;   phi_log(i)  = ph_i;
    px_log(i)     = xt_i;   py_log(i)   = yt_i;
    pitch_log(i)  = pit_i;  roll_log(i) = rol_i;

    R_pl_i = sqrt(xt_i^2 + yt_i^2);
    if R_pl_i < 10
        fd_full(i)    = 0;
        Pr_full_dB(i) = Pn_dB;
        Pr_full_W(i)  = 10^(Pn_dB/10);
        continue;
    end

    dz_i   = zt_start - hr;
    R_sl_i = sqrt(R_pl_i^2 + dz_i^2);
    el_i   = atand(dz_i / R_pl_i);

    % Doppler
    lx_i = xt_i/R_pl_i;  ly_i = yt_i/R_pl_i;
    cos_v = max(-1, min(1, (vx_i*lx_i + vy_i*ly_i) / target_speed));
    fd_full(i) = -(2/lambda) * target_speed * cos_v;

    % Elevation gain only (azimuth assumed bore-sight for full time-axis plot)
    u_el_i = pi * De * sind(el_i);
    g_el_i = (abs(u_el_i) < 1e-9) + (abs(u_el_i) >= 1e-9) * (sin(u_el_i)/u_el_i)^2;
    G_i    = Gdash * 1.0 * g_el_i;   % azimuth factor = 1 (bore-sight assumed)

    % Two-ray factor
    dd_i  = sqrt(R_pl_i^2 + (zt_start-hr)^2);
    di_i  = sqrt(R_pl_i^2 + (zt_start+hr)^2);
    Ed_i  = (1/dd_i)*exp(-1j*k0*dd_i);
    Ei_i  = Gamma*(1/di_i)*exp(-1j*k0*di_i);
    Fp4_i = (abs(Ed_i+Ei_i)/abs(Ed_i))^4;

    Pr_i          = (Pt * G_i^2 * lambda^2 * sig_i * Fp4_i) / ((4*pi)^3 * R_sl_i^4);
    Pr_full_W(i)  = max(Pr_i, 10^(Pn_dB/10));
    Pr_full_dB(i) = max(10*log10(Pr_i + eps), Pn_dB);
end

Pr_full_max = max(Pr_full_dB);
fprintf('  Done.  Max Pr = %.2f dBW  |  Noise = %.2f dBW\n\n', Pr_full_max, Pn_dB);

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 10 — RCS SUMMARY TO CONSOLE
%  ───────────────────────────────────────────────────────────────────────────

sigma_pos = sigma_full(sigma_full > 1e-12);

fprintf('══════════════════════════════════════════════════════════════\n');
fprintf('  RCS SUMMARY ALONG FLIGHT PATH\n');
fprintf('══════════════════════════════════════════════════════════════\n');
fprintf('  Max RCS  : %.4f m²  =  %.2f dBsm\n', max(sigma_full),   10*log10(max(sigma_full)));
fprintf('  Min RCS  : %.4f m²  =  %.2f dBsm\n', min(sigma_pos),    10*log10(min(sigma_pos)));
fprintf('  Mean RCS : %.4f m²  =  %.2f dBsm\n', mean(sigma_full),  10*log10(mean(sigma_full)));
fprintf('  θ range  : %.1f° to %.1f°\n', min(theta_log), max(theta_log));
fprintf('  φ range  : %.1f° to %.1f°\n', min(phi_log),   max(phi_log));
fprintf('  Pitch    : %.1f° to %.1f°\n', rad2deg(min(pitch_log)), rad2deg(max(pitch_log)));
fprintf('  Roll     : %.1f° to %.1f°\n', rad2deg(min(roll_log)),  rad2deg(max(roll_log)));
fprintf('══════════════════════════════════════════════════════════════\n\n');

% Sample table — 10 equally-spaced points along path
ci = round(linspace(1, N_full, 10));
fprintf('%-6s | %-8s | %-8s | %-7s | %-7s | %-7s | %-7s | %-10s | %-10s\n', ...
        'Step','x (m)','y (m)','θ CST','φ CST','Pitch°','Roll°','σ (m²)','σ (dBsm)');
fprintf('%s\n', repmat('-', 1, 90));
for k = 1:10
    ii = ci(k);
    fprintf('%-6d | %-8.1f | %-8.1f | %-7.1f | %-7.1f | %-7.1f | %-7.1f | %-10.4f | %-10.2f\n', ...
            ii, px_log(ii), py_log(ii), theta_log(ii), phi_log(ii), ...
            rad2deg(pitch_log(ii)), rad2deg(roll_log(ii)), ...
            sigma_full(ii), 10*log10(max(sigma_full(ii), 1e-30)));
end
fprintf('%s\n\n', repmat('-', 1, 90));

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 11 — TIME-DOPPLER BINNING
%  ───────────────────────────────────────────────────────────────────────────

fd_max_theoretical = 2 * target_speed / lambda;
fd_max_bin = ceil(fd_max_theoretical / 200) * 200 + 400;  % round up + margin
fd_min_bin = -fd_max_bin;

N_bins       = 200;
N_time_slots = 300;

bw   = (fd_max_bin - fd_min_bin) / N_bins;
be   = linspace(fd_min_bin, fd_max_bin, N_bins+1);
bc   = (be(1:end-1) + be(2:end)) / 2;
te   = linspace(0, total_sim_time, N_time_slots+1);
tc_p = (te(1:end-1) + te(2:end)) / 2;
dt_slot = total_sim_time / N_time_slots;

bin_W  = zeros(N_time_slots, N_bins);
bin_ct = zeros(N_time_slots, N_bins);

for i = 1:N_full
    if fd_full(i) < fd_min_bin || fd_full(i) > fd_max_bin, continue; end
    b  = max(1, min(N_bins,       floor((fd_full(i) - fd_min_bin)/bw) + 1));
    ts = max(1, min(N_time_slots, floor(t_full(i)   / dt_slot) + 1));
    bin_W(ts,b)  = bin_W(ts,b)  + Pr_full_W(i);
    bin_ct(ts,b) = bin_ct(ts,b) + 1;
end

bin_dB = Pn_dB * ones(N_time_slots, N_bins);
occ = bin_ct > 0;
bin_dB(occ) = 10*log10(bin_W(occ));
bin_dB = max(bin_dB, Pn_dB);

bPmin = Pn_dB;
bPmax = max(bin_dB(:));

fprintf('  Doppler bins: %d occupied / %d total  (bin width = %.1f Hz)\n\n', ...
        sum(occ(:)), N_time_slots*N_bins, bw);

%% ═══════════════════════════════════════════════════════════════════════════
%  FIGURES
%% ═══════════════════════════════════════════════════════════════════════════

%% ─── FIGURE 1: PPI RADAR DISPLAY ───────────────────────────────────────────
fig1 = figure('Color','w','Position',[50 50 1200 950]);
surf(X_grid/1000, Y_grid/1000, zeros(size(X_grid)), Pr_display_dB, ...
     'EdgeColor','none','FaceColor','interp');
view(2);  hold on;  axis equal;
colormap(jet(256));
caxis([Pn_dB-3, max(Pr_display_dB(:))]);
cb1 = colorbar;
ylabel(cb1,'Received Power (dBW)','Color','k','FontSize',12,'FontWeight','bold');
set(cb1,'Color','k');
xlabel('X (km) →  East', 'Color','k','FontSize',14,'FontWeight','bold');
ylabel('Y (km) →  North','Color','k','FontSize',14,'FontWeight','bold');
set(gca,'Color','w','XColor','k','YColor','k','FontSize',12);
grid on;  set(gca,'GridColor','k','GridAlpha',0.3);

% Cardinal markers
plot3([-Rmax Rmax]/1000, [0 0],        [1 1],'w-','LineWidth',1.5);
plot3([0 0],             [-Rmax Rmax]/1000, [1 1],'w-','LineWidth',1.5);
plot3(0,0,2,'wo','MarkerSize',16,'MarkerFaceColor','w','LineWidth',2);
text(0.12,-0.15,2,'RADAR','Color','w','FontSize',11,'FontWeight','bold');

% ---- Title (two lines) ----
title({'Radar PPI Display'}, ...
      'Color', 'k', 'FontSize', 16, 'FontWeight', 'bold');

% ---- Direction Labels (smaller and moved inward) ----
label_r = 0.85 * Rmax / 1000;   % more inward than before
dir_fs  = 12;                   % smaller font size

text(0, label_r, 1, 'NORTH', ...
    'Color', 'w', 'FontSize', dir_fs, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');

text(label_r, 0, 1, 'EAST', ...
    'Color', 'w', 'FontSize', dir_fs, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');

text(0, -label_r, 1, 'SOUTH', ...
    'Color', 'w', 'FontSize', dir_fs, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');

text(-label_r, 0, 1, 'WEST', ...
    'Color', 'w', 'FontSize', dir_fs, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle');
xlim([-Rmax Rmax]/1000);  ylim([-Rmax Rmax]/1000);

%% ─── FIGURE 2: CONTINUOUS DOPPLER vs TIME ──────────────────────────────────
cmap_d = jet(256);

fig2 = figure('Color','w','Position',[70 70 1400 620]);
ax2  = axes('Parent',fig2);
hold(ax2,'on');
set(ax2,'Color', cmap_d(1,:));   % axes background = noise-floor colour

for seg = 1:N_full-1
    C_avg  = (Pr_full_dB(seg) + Pr_full_dB(seg+1)) / 2;
    cn     = max(0, min(1, (C_avg - Pn_dB) / (Pr_full_max - Pn_dB + eps)));
    ci_c   = max(1, min(256, round(cn*255)+1));
    plot(ax2, [t_full(seg), t_full(seg+1)], [fd_full(seg), fd_full(seg+1)], ...
         '-', 'Color', cmap_d(ci_c,:), 'LineWidth', 2);
end

% Invisible scatter solely to anchor the colorbar
h_sc = scatter(ax2, t_full, fd_full, 1, Pr_full_dB, 'filled');
h_sc.Visible = 'off';
colormap(ax2, jet(256));
cb2 = colorbar(ax2);
caxis(ax2, [Pn_dB, Pr_full_max]);
ylabel(cb2,'Received Power P_r (dBW)','FontSize',11,'FontWeight','bold');

yline(ax2, 0, 'w--', 'LineWidth',1.5);
xline(ax2, trajectory_time, 'w--', 'LineWidth',1.5);

xlabel(ax2,'Time (s)','FontSize',13,'FontWeight','bold');
ylabel(ax2,'Doppler Frequency  f_d (Hz)','FontSize',13,'FontWeight','bold');
title(ax2, {sprintf('Doppler Frequency vs Time | CST RCS + Attitude | v = %.0f m/s | 9 GHz', target_speed), ...
            sprintf('Mean \\sigma = %.4f m²  (%.1f dBsm) | Pitch \\approx %.1f° | Max |Roll| = %.1f°', ...
                    mean(sigma_full), 10*log10(mean(sigma_full)), ...
                    abs(rad2deg(mean(pitch_log))), rad2deg(max(abs(roll_log))))}, ...
     'FontSize',12,'FontWeight','bold');
xlim(ax2, [0, total_sim_time]);
ylim(ax2, [fd_min_bin*1.15, fd_max_bin*1.15]);
% grid(ax2,'on');
% set(ax2,'GridColor','k','GridAlpha',0.2,'XColor','k','YColor','k','FontSize',11);
hold(ax2,'off');

%% ─── FIGURE 3: BINNED TIME-DOPPLER MAP ─────────────────────────────────────
cmap_b = jet(256);

fig3 = figure('Color','w','Position',[90 90 1400 700]);
ax3  = axes('Parent',fig3);
hold(ax3,'on');

% Paint background as noise-floor colour in one rectangle (fast)
fill(ax3, [0 total_sim_time total_sim_time 0], ...
          [fd_min_bin fd_min_bin fd_max_bin fd_max_bin], ...
          cmap_b(1,:), 'EdgeColor','none');

% Paint occupied bins only
for ts = 1:N_time_slots
    for b = 1:N_bins
        if bin_ct(ts,b) == 0, continue; end
        tL = te(ts);   tR = te(ts+1);
        fB = be(b);    fT = be(b+1);
        cn = max(0, min(1, (bin_dB(ts,b) - bPmin)/(bPmax - bPmin + eps)));
        ci_b = max(1, min(256, round(cn*255)+1));
        fill(ax3, [tL tR tR tL], [fB fB fT fT], cmap_b(ci_b,:), 'EdgeColor','none');
    end
end

yline(ax3, 0, 'w--', 'LineWidth',2);
xline(ax3, trajectory_time, 'w--', 'LineWidth',1.8);
text(ax3, trajectory_time + total_sim_time*0.005, fd_max_bin*0.82, ...
     sprintf('End of\nflight\nt=%.1fs', trajectory_time), ...
     'Color','w','FontSize',9,'FontWeight','bold');

% Anchor colorbar
scatter(ax3, tc_p(1),   bc(1),   1, bPmin, 'filled','Visible','off');
scatter(ax3, tc_p(end), bc(end), 1, bPmax, 'filled','Visible','off');
colormap(ax3, jet(256));
cb3 = colorbar(ax3);
caxis(ax3, [bPmin, bPmax]);
ylabel(cb3,'Received Power P_r (dBW)','FontSize',11,'FontWeight','bold');

xlabel(ax3,'Time (s)','FontSize',13,'FontWeight','bold');
ylabel(ax3,'Doppler Frequency  f_d (Hz)','FontSize',13,'FontWeight','bold');
title(ax3, {sprintf('Time–Doppler Power Map | Binned (%d bins × %d slots) | CST RCS + Attitude', N_bins, N_time_slots), ...
            sprintf('v = %.0f m/s | Bin width = %.1f Hz | Background = Noise Floor', target_speed, bw)}, ...
     'FontSize',12,'FontWeight','bold');

tick_step = max(200, round(fd_max_bin/5/100)*100);
yticks(ax3, fd_min_bin:tick_step:fd_max_bin);
set(ax3, 'Color', cmap_b(1,:), 'XColor','k','YColor','k','FontSize',11);
xlim(ax3, [0, total_sim_time]);
ylim(ax3, [fd_min_bin, fd_max_bin]);
box(ax3,'on');  hold(ax3,'off');

%% ─── FIGURE 4: RCS vs TIME (NEW — shows how CST RCS varies along path) ─────

sigma_dBsm_full = 10*log10(max(sigma_full, 1e-12));

fig4 = figure('Color','w','Position',[110 110 1400 500]);
ax4a = subplot(3,1,1,'Parent',fig4);
ax4b = subplot(3,1,2,'Parent',fig4);
ax4c = subplot(3,1,3,'Parent',fig4);

% RCS in dBsm
yyaxis(ax4a,'left');
plot(ax4a, t_full, sigma_dBsm_full, 'b-', 'LineWidth',1.5);
ylabel(ax4a,'RCS  \sigma  (dBsm)','FontSize',11,'FontWeight','bold');
xline(ax4a, trajectory_time,'r--','LineWidth',1.5);
title(ax4a,'CST RCS Along Flight Path — Effect of Aspect Angle Change','FontSize',12,'FontWeight','bold');
xlim(ax4a,[0 total_sim_time]);  grid(ax4a,'on');  set(ax4a,'FontSize',10);

% CST angles (theta and phi)
plot(ax4b, t_full, theta_log, 'r-', 'LineWidth',1.5); hold(ax4b,'on');
plot(ax4b, t_full, phi_log,   'b-', 'LineWidth',1.5);
legend(ax4b,'\theta_{CST} (polar)','\ \phi_{CST} (azimuthal)','Location','best','FontSize',9);
ylabel(ax4b,'Angle (°)','FontSize',11,'FontWeight','bold');
xline(ax4b, trajectory_time,'r--','LineWidth',1.5);
xlim(ax4b,[0 total_sim_time]);  grid(ax4b,'on');  set(ax4b,'FontSize',10);
title(ax4b,'CST Look-up Angles (Body Frame) vs Time','FontSize',11,'FontWeight','bold');

% Attitude angles
plot(ax4c, t_full, rad2deg(pitch_log), 'g-', 'LineWidth',1.5); hold(ax4c,'on');
plot(ax4c, t_full, rad2deg(roll_log),  'm-', 'LineWidth',1.5);
legend(ax4c,'Pitch (°)','Roll (°)','Location','best','FontSize',9);
xlabel(ax4c,'Time (s)','FontSize',11,'FontWeight','bold');
ylabel(ax4c,'Attitude (°)','FontSize',11,'FontWeight','bold');
xline(ax4c, trajectory_time,'r--','LineWidth',1.5);
xlim(ax4c,[0 total_sim_time]);  grid(ax4c,'on');  set(ax4c,'FontSize',10);
title(ax4c,'Drone Attitude Along Path (Pitch = drag-balance, Roll = banked turn)','FontSize',11,'FontWeight','bold');

%% ─── FIGURE 5: FLIGHT PATH COLOURED BY RCS ─────────────────────────────────
fig5 = figure('Color','w','Position',[130 130 800 620]);
scatter(px_log/1000, py_log/1000, 15, sigma_dBsm_full, 'filled');
colormap(jet);
cb5 = colorbar;
ylabel(cb5,'RCS  \sigma  (dBsm)','FontSize',11,'FontWeight','bold');
hold on;


xlabel('X (km) →  East', 'FontSize',14,'FontWeight','bold');
ylabel('Y (km) →  North','FontSize',14,'FontWeight','bold');
title('Flight Path Coloured by CST-Derived RCS','FontSize',13,'FontWeight','bold');
grid on;  axis equal;  set(gca,'FontSize',12);

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 12 — DETECTION & POWER SUMMARY
%  ───────────────────────────────────────────────────────────────────────────

fprintf('══════════════════════════════════════════════════════════════\n');
fprintf('  POWER SUMMARY\n');
fprintf('══════════════════════════════════════════════════════════════\n');
fprintf('  Max P_r          : %.2f dBW\n', Pr_full_max);
fprintf('  Noise floor      : %.2f dBW\n', Pn_dB);
fprintf('  Dynamic range    : %.2f dB\n',  Pr_full_max - Pn_dB);
fprintf('  Max binned power : %.2f dBW\n', bPmax);
fprintf('══════════════════════════════════════════════════════════════\n\n');

if ~isempty(detect_log)
    fprintf('RADAR DETECTED TARGET\n');
    fprintf('  Total hits    : %d\n',   size(detect_log,1));
    fprintf('  Max P_r       : %.2f dBW\n', max(detect_log(:,7)));
    fprintf('  Peak SNR      : %.2f dB\n',  max(detect_log(:,7)) - Pn_dB);
    fprintf('  RCS at hits   : %.4f to %.4f m²  (%.1f to %.1f dBsm)\n', ...
            min(detect_log(:,8)), max(detect_log(:,8)), ...
            min(detect_log(:,9)), max(detect_log(:,9)));
else
    fprintf('No detections above 3 dB SNR threshold.\n');
end

%% ═══════════════════════════════════════════════════════════════════════════
%  LOCAL FUNCTIONS
%% ═══════════════════════════════════════════════════════════════════════════

function [xt, yt, vx_n, vy_n, sigma, theta_cst, phi_cst, in_fl, pitch_now, roll_now] = ...
    get_state_att(t_now, spd, px, py, vxp, vyp, pitch_p, roll_p, ...
                  scum, Np, totlen, zt, hr, rcs_int)

    dist = spd * t_now;

    if dist >= totlen
        % Past end of defined path — freeze at final waypoint
        xt       = px(end);    yt       = py(end);
        vx_n     = vxp(end);   vy_n     = vyp(end);
        pitch_now = pitch_p(end);
        roll_now  = roll_p(end);
        in_fl     = false;
    else
        % Interpolate position and attitude from arc-length tables
        idx  = find(scum <= dist, 1, 'last');
        idx  = min(idx, Np-1);
        frac = (dist - scum(idx)) / (scum(idx+1) - scum(idx) + eps);
        frac = min(max(frac, 0), 1);

        xt   = px(idx)  + frac*(px(idx+1)  - px(idx));
        yt   = py(idx)  + frac*(py(idx+1)  - py(idx));
        vx_n = vxp(idx) + frac*(vxp(min(idx+1,Np)) - vxp(idx));
        vy_n = vyp(idx) + frac*(vyp(min(idx+1,Np)) - vyp(idx));

        % Re-normalise to exact target speed (interpolation can introduce small errors)
        vm = sqrt(vx_n^2 + vy_n^2);
        if vm > 0
            vx_n = spd * vx_n / vm;
            vy_n = spd * vy_n / vm;
        end

        pitch_now = pitch_p(idx) + frac*(pitch_p(min(idx+1,Np)) - pitch_p(idx));
        roll_now  = roll_p(idx)  + frac*(roll_p(min(idx+1,Np))  - roll_p(idx));
        in_fl     = true;
    end

    % Convert geometry to body-frame CST angles and look up RCS
    [theta_cst, phi_cst] = world_to_cst_angles(xt, yt, zt, hr, vx_n, vy_n, pitch_now, roll_now);
    sigma = max(rcs_int(theta_cst, phi_cst), 1e-12);   % floor at 1 μm² to avoid log(0)
end

% ───────────────────────────────────────────────────────────────────────────
function [theta_cst, phi_cst] = world_to_cst_angles(xt, yt, zt, hr, vx, vy, pitch_r, roll_r)


    % Step 1: LOS vector (drone → radar) in world frame
    Vgx = -xt;        % world X component
    Vgy = -yt;        % world Y component
    Vgz = hr - zt;    % world Z component (radar above ground, drone at zt)
    R_slant = sqrt(Vgx^2 + Vgy^2 + Vgz^2);

    if R_slant < 1e-6
        theta_cst = 90;  phi_cst = 0;  return;
    end

    % Step 2: YAW  — rotate world frame into drone heading frame
    psi = atan2(vy, vx);    % drone heading [rad]
    cp_psi = cos(psi);  sp_psi = sin(psi);

    V1x =  Vgx*cp_psi + Vgy*sp_psi;
    V1y = -Vgx*sp_psi + Vgy*cp_psi;
    V1z =  Vgz;

    % Step 3: PITCH — rotate about body Y-axis
    cp = cos(pitch_r);  sp = sin(pitch_r);

    V2x =  V1x*cp + V1z*sp;
    V2y =  V1y;
    V2z = -V1x*sp + V1z*cp;

    % Step 4: ROLL — rotate about body X-axis
    cr = cos(roll_r);  sr = sin(roll_r);

    Vbx =  V2x;
    Vby =  V2y*cr - V2z*sr;
    Vbz =  V2y*sr + V2z*cr;

    % Step 5: Convert body-frame vector to CST spherical angles
    %  Clamp Vbz/R to [-1,1] to guard against floating-point rounding
    theta_cst = acosd(max(-1, min(1, Vbz / R_slant)));   % [°]  0 … 180
    phi_cst   = mod(atan2d(Vby, Vbx), 360);              % [°]  0 … 360
end