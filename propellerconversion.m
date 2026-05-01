%% ═══════════════════════════════════════════════════════════════════════════
%  PROPELLER MICRO-DOPPLER SIMULATION — CST RCS + DRONE ATTITUDE

%% ═══════════════════════════════════════════════════════════════════════════

clear; clc; close all;

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 1 — LOAD CST PROPELLER RCS DATA

fprintf('══════════════════════════════════════════════════════════════\n');
fprintf('  LOADING CST PROPELLER RCS DATA\n');
fprintf('══════════════════════════════════════════════════════════════\n');

cst_filename = 'propeller_db_m2.txt';

if ~isfile(cst_filename)
    error(['CST propeller file "%s" not found in:\n  %s\n' ...
           'Place the file in the same folder as this script.'], ...
           cst_filename, pwd);
end

% Parse file manually to handle any whitespace/delimiter variation
fid = fopen(cst_filename, 'r');
fgetl(fid);   % skip header label line
fgetl(fid);   % skip dash separator line
raw_data = [];
while ~feof(fid)
    line = fgetl(fid);
    if ischar(line) && ~isempty(strtrim(line))
        vals = sscanf(strtrim(line), '%f');
        if length(vals) >= 3
            raw_data(end+1, :) = vals(1:3);  %#ok<AGROW>
        end
    end
end
fclose(fid);

theta_cst_raw = raw_data(:, 1);       % [deg]  polar angle
phi_cst_raw   = raw_data(:, 2);       % [deg]  azimuthal angle
rcs_dBsm      = raw_data(:, 3);       % [dBsm]
rcs_m2        = 10.^(rcs_dBsm / 10); % [m²]

fprintf('  File   : %s\n', cst_filename);
fprintf('  Points : %d\n', length(theta_cst_raw));
fprintf('  Theta  : %.1f° to %.1f°\n', min(theta_cst_raw), max(theta_cst_raw));
fprintf('  Phi    : %.1f° to %.1f°\n', min(phi_cst_raw),   max(phi_cst_raw));
fprintf('  RCS    : %.2f to %.2f dBsm  |  Max = %.6f m²\n\n', ...
        min(rcs_dBsm), max(rcs_dBsm), max(rcs_m2));

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 2 — BUILD 2-D RCS INTERPOLANT

rcs_interp = scatteredInterpolant(theta_cst_raw, phi_cst_raw, rcs_m2, ...
                                   'linear', 'nearest');

fprintf('  Interpolant built (linear / nearest-edge)  ✓\n\n');

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 3 — RADAR SYSTEM PARAMETERS
%  ───────────────────────────────────────────────────────────────────────────

fprintf('══════════════════════════════════════════════════════════════\n');
fprintf('  RADAR & SCENARIO PARAMETERS\n');
fprintf('══════════════════════════════════════════════════════════════\n');

hr       = 150;     % [m]   radar antenna height
zt_start = 250;     % [m]   drone altitude (constant)

Pt       = 25e3;    % [W]   peak transmitted power
f        = 9e9;     % [Hz]  carrier frequency (X-band)
c        = 3e8;     % [m/s]
lambda   = c / f;   % [m]   wavelength
k0       = 2*pi / lambda;

Gdash    = 1000;    % [-]   peak antenna gain (linear)
D_az     = 4.0;     % [m]   azimuth aperture
D_el     = 0.3;     % [m]   elevation aperture
Da       = D_az / lambda;
De       = D_el / lambda;

Gamma    = -0.7;    % [-]   two-ray reflection coefficient

tau      = 120e-9;
B        = 1 / tau;
kB       = 1.38e-23;
T_sys    = 290;
Pn       = kB * T_sys * B;
Pn_dB    = 10*log10(Pn);
Pn_W     = Pn;

fprintf('  Frequency    : %.1f GHz  |  Lambda : %.4f m\n', f/1e9, lambda);
fprintf('  Pt           : %.0f kW   |  Gain   : %.0f (linear)\n', Pt/1e3, Gdash);
fprintf('  Noise floor  : %.2f dBW\n', Pn_dB);
fprintf('  Radar height : %d m    |  Drone alt : %d m\n\n', hr, zt_start);

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 4 — DRONE PHYSICAL PARAMETERS (for attitude model)
%  ───────────────────────────────────────────────────────────────────────────

drone_mass    = 1.0;           % [kg]
g_accel       = 9.81;          % [m/s²]
Cd            = 0.8;           % [-]
A_frontal     = (15.309/100) * (3.0/100) + 4*0.08*0.01 + 4*0.02*0.02;  % [m²]
Cd_A          = Cd * A_frontal;                                           % [m²]
rho_air       = 1.225;         % [kg/m³]
max_pitch_rad = deg2rad(50);
max_roll_rad  = deg2rad(60);

fprintf('  Drone mass : %.1f kg  |  Cd×A : %.5f m²\n\n', drone_mass, Cd_A);

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 5 — PROPELLER PARAMETERS
%
propeller_rpm  = 4000;
Omega          = propeller_rpm * 2*pi / 60;    % [rad/s]  TRUE angular rate
blade_length   = 0.08;                          % [m]      = 80 mm radius
prop_offset_z  = 0.05;                          % [m]
arm_length     = 0.16;                          % [m]

arm_angles_deg = [45, 135, 225, 315];
spin_dir       = [+1,  -1,  +1,  -1];
phi0_props     = [0, pi/4, pi/2, 3*pi/4];     % initial blade phase offsets

fd_blade_amp   = (2/lambda) * Omega * blade_length;  % [Hz] theoretical peak micro-Doppler

fprintf('══════════════════════════════════════════════════════════════\n');
fprintf('  PROPELLER PARAMETERS\n');
fprintf('══════════════════════════════════════════════════════════════\n');
fprintf('  Propellers    : 4  (2 blades each = 8 blades total)\n');
fprintf('  RPM           : %d\n', propeller_rpm);
fprintf('  Omega         : %.2f rad/s\n', Omega);
fprintf('  Blade radius  : %.0f mm\n', blade_length*1000);
fprintf('  Tip speed     : %.2f m/s\n', Omega*blade_length);
fprintf('  Peak fd (micro-Doppler): ±%.1f Hz\n\n', fd_blade_amp);

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 6 — FLIGHT PATH
%  ───────────────────────────────────────────────────────────────────────────

target_speed = 40;   % [m/s]

waypoints_x = [1000,  800,  400,    0, -300, -600, -400, -200, -500, -800, -3000];
waypoints_y = [1000, 1400, 1600, 1200,  800,  500,  200, -200, -600, -800, -2000];

N_path   = 5000;
t_wp     = linspace(0, 1, length(waypoints_x));
t_fine   = linspace(0, 1, N_path);

path_x = spline(t_wp, waypoints_x, t_fine);
path_y = spline(t_wp, waypoints_y, t_fine);

ds_path      = sqrt(diff(path_x).^2 + diff(path_y).^2);
s_cumulative = [0, cumsum(ds_path)];
total_path_length = s_cumulative(end);
flight_time       = total_path_length / target_speed;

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
fprintf('  Start  : (%.0f, %.0f) m\n', path_x(1), path_y(1));
fprintf('  End    : (%.0f, %.0f) m\n', path_x(end), path_y(end));
fprintf('  Length : %.1f m  |  Speed : %.0f m/s  |  Time : %.2f s\n\n', ...
        total_path_length, target_speed, flight_time);

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 7 — ATTITUDE ANGLES ALONG PATH
%  ───────────────────────────────────────────────────────────────────────────

ax_path = zeros(1, N_path);
ay_path = zeros(1, N_path);

for i = 2:N_path-1
    dt_local   = ds_path(i) / (target_speed + eps);
    ax_path(i) = (vx_path(i+1) - vx_path(i-1)) / (2*dt_local);
    ay_path(i) = (vy_path(i+1) - vy_path(i-1)) / (2*dt_local);
end
ax_path(1) = ax_path(2);   ax_path(end) = ax_path(end-1);
ay_path(1) = ay_path(2);   ay_path(end) = ay_path(end-1);

pitch_path = zeros(1, N_path);
roll_path  = zeros(1, N_path);

for i = 1:N_path
    spd = sqrt(vx_path(i)^2 + vy_path(i)^2);
    if spd < 0.1, continue; end
    ux = vx_path(i)/spd;   uy = vy_path(i)/spd;

    F_drag        = 0.5 * rho_air * spd^2 * Cd_A;
    pitch_path(i) = max(-atan2(F_drag, drone_mass*g_accel), -max_pitch_rad);

    a_lat         = -ax_path(i)*uy + ay_path(i)*ux;
    roll_path(i)  = max(-max_roll_rad, min(max_roll_rad, atan2(a_lat, g_accel)));
end

roll_path = movmean(roll_path, 15);
roll_path = max(-max_roll_rad, min(max_roll_rad, roll_path));

fprintf('  Pitch : %.1f° to %.1f°  |  Roll : %.1f° to %.1f°\n\n', ...
        rad2deg(min(pitch_path)), rad2deg(max(pitch_path)), ...
        rad2deg(min(roll_path)),  rad2deg(max(roll_path)));

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 8 — COMPUTE BLADE DOPPLER + POWER ALONG FLIGHT PATH

N_vis_cycles = 35;
Omega_vis    = N_vis_cycles * 2*pi / flight_time;   % [rad/s] visual only
N_plot       = min(N_vis_cycles * 80, 10000);
t_plot       = linspace(0, flight_time, N_plot);

fprintf('  Sampling : %d time points  |  Omega_vis = %.2f rad/s  |  Omega_true = %.2f rad/s\n\n', ...
        N_plot, Omega_vis, Omega);

% Pre-allocate outputs
fd_blade    = zeros(4, 2, N_plot);    % Doppler   [Hz]  per propeller per blade
Pr_blade_W  = zeros(4, 2, N_plot);    % Power     [W]   per propeller per blade
xt_v        = zeros(1, N_plot);       % drone X position log
yt_v        = zeros(1, N_plot);       % drone Y position log
Rpl_v       = zeros(1, N_plot);       % planar range log
valid_step  = false(1, N_plot);       % logical: is this step within path?

fprintf('  Computing blade Doppler + Power (CST RCS + Attitude)...\n');

for i = 1:N_plot

    ti   = t_plot(i);
    dist = target_speed * ti;

    % ── Interpolate drone state from path ──────────────────────────────────
    if dist >= total_path_length
        xi    = path_x(end);   yi    = path_y(end);
        vxi   = vx_path(end);  vyi   = vy_path(end);
        pit_i = pitch_path(end);
        rol_i = roll_path(end);
    else
        idx = find(s_cumulative <= dist, 1, 'last');
        idx = min(idx, N_path-1);
        fr  = min(max((dist - s_cumulative(idx)) / ...
                       (s_cumulative(idx+1) - s_cumulative(idx) + eps), 0), 1);

        xi    = path_x(idx)  + fr*(path_x(idx+1)  - path_x(idx));
        yi    = path_y(idx)  + fr*(path_y(idx+1)  - path_y(idx));
        vxi   = vx_path(idx) + fr*(vx_path(min(idx+1,N_path))  - vx_path(idx));
        vyi   = vy_path(idx) + fr*(vy_path(min(idx+1,N_path))  - vy_path(idx));
        pit_i = pitch_path(idx) + fr*(pitch_path(min(idx+1,N_path)) - pitch_path(idx));
        rol_i = roll_path(idx)  + fr*(roll_path(min(idx+1,N_path))  - roll_path(idx));
    end

    % Re-normalise velocity to exact target speed
    vm = sqrt(vxi^2 + vyi^2);
    if vm > 0, vxi = target_speed*vxi/vm;  vyi = target_speed*vyi/vm; end

    % Drone planar range
    Rpl = sqrt(xi^2 + yi^2);
    xt_v(i) = xi;  yt_v(i) = yi;  Rpl_v(i) = Rpl;
    if Rpl < 10, continue; end   % too close to radar — skip

    % Geometry for THIS drone position
    dz   = zt_start - hr;          % vertical separation target-radar [m]
    elev = atand(dz / Rpl);        % elevation angle to target [°]

    % Horizontal LOS unit vector (drone → radar direction, horizontal plane)
    lx = -xi/Rpl;   ly = -yi/Rpl;  % note SIGN: points from drone TOWARD radar

    % Elevation gain of radar antenna
    ue = pi * De * sind(elev);
    g_el = (abs(ue) < 1e-9) + (abs(ue) >= 1e-9) * (sin(ue)/ue)^2;
    G_el = Gdash * g_el;   % azimuth assumed bore-sight for Doppler plots

    % Two-ray propagation factor (flat-Earth model)
    dd  = sqrt(Rpl^2 + (zt_start - hr)^2);
    di  = sqrt(Rpl^2 + (zt_start + hr)^2);
    Ed  = (1/dd)*exp(-1j*k0*dd);
    Ei  = Gamma*(1/di)*exp(-1j*k0*di);
    Fp4 = (abs(Ed + Ei))^4 * dd^4;   % = |F|^4 normalised to free-space

    % Drone heading angle [rad]
    heading = atan2(vyi, vxi);

    valid_step(i) = true;

    % ── Loop over 4 propellers × 2 blades ─────────────────────────────────
    for p = 1:4

        % Hub position in world frame
        arm_world_angle = deg2rad(arm_angles_deg(p)) + heading;
        hub_x = xi + arm_length * cos(arm_world_angle);
        hub_y = yi + arm_length * sin(arm_world_angle);
        hub_z = zt_start + prop_offset_z;

        % Visual blade angle (reduced rate for display clarity — see note above)
        a1_vis = spin_dir(p) * Omega_vis * ti + phi0_props(p);

        for b = 1:2

            % Blade angle for THIS blade (blades are 180° apart on hub)
            ang_vis = a1_vis + (b-1)*pi;

            % ── BLADE TIP POSITION (world frame) ─────────────────────────
            tip_x = hub_x + blade_length * cos(ang_vis);
            tip_y = hub_y + blade_length * sin(ang_vis);
            tip_z = hub_z;

            % ── BLADE TIP VELOCITY — uses TRUE Omega for correct Doppler ─
            %
            %  v_rot = d/dt [r·cos(Ω·t), r·sin(Ω·t)] = [−r·Ω·sin, r·Ω·cos]
            %  The visual angle gives the instantaneous orientation;
            %  the true Omega gives the correct speed magnitude.
            %
            vrot_x = -blade_length * Omega * spin_dir(p) * sin(ang_vis);
            vrot_y =  blade_length * Omega * spin_dir(p) * cos(ang_vis);

            % Total blade tip velocity = drone body + rotational
            vtip_x = vxi + vrot_x;
            vtip_y = vyi + vrot_y;   % blade rotates in horizontal plane

            % ── BLADE DOPPLER ─────────────────────────────────────────────
            %
            %  Full 3-D:  fd = −(2/λ) · v_tip · LOS_unit_3D
            %
            %  Since blade velocity has no Z component, and the horizontal
            %  LOS unit vector is (lx, ly) = (−xi/Rpl, −yi/Rpl):
            %
            %    v_tip · LOS_3D = vtip_x·(lx·cos(elev)) + vtip_y·(ly·cos(elev))
            %                   = (vtip_x·lx + vtip_y·ly) · cos(elev)
            %
            %  cos(elev) = Rpl / R_slant  — this correctly scales the
            %  horizontal dot product by the elevation foreshortening.
            %
            fd_blade(p, b, i) = -(2/lambda) * (vtip_x*lx + vtip_y*ly) * cosd(elev);

            % ── CST RCS LOOK-UP FOR THIS BLADE TIP ───────────────────────
            %
            %  The LOS vector from BLADE TIP to radar is computed, then
            %  rotated into the drone body frame via the ZYX Euler chain.
            %  This correctly accounts for the drone's pitch and roll.
            %
            [theta_b, phi_b] = world_to_cst_angles( ...
                tip_x, tip_y, tip_z, hr, vxi, vyi, pit_i, rol_i);

            sigma_b = max(rcs_interp(theta_b, phi_b), 1e-12);

            % ── RADAR RANGE EQUATION FOR THIS BLADE ──────────────────────
            %
            %  Uses the slant range from BLADE TIP to radar.
            %  Fp4 is the two-ray factor (computed from drone centre — close
            %  enough given blade_length << Rpl).
            %
            Rtip_sl = sqrt(tip_x^2 + tip_y^2 + (tip_z - hr)^2);  % slant range to tip

            Pr_W = (Pt * G_el^2 * lambda^2 * sigma_b * Fp4) / ...
                   ((4*pi)^3 * Rtip_sl^4);

            Pr_blade_W(p, b, i) = max(Pr_W, Pn_W);
        end
    end
end

fprintf('  Done!\n\n');

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 9 — TIME-DOPPLER BINNING
%  ───────────────────────────────────────────────────────────────────────────

fd_body_max  = (2/lambda) * target_speed;      % body Doppler max [Hz]
fd_total_max = fd_body_max + fd_blade_amp;      % total expected max [Hz]
fd_max_bin   = ceil(fd_total_max/500)*500 + 500;
fd_min_bin   = -fd_max_bin;

N_bins       = 200;
N_time_slots = 300;
bin_width    = (fd_max_bin - fd_min_bin) / N_bins;
bin_edges    = linspace(fd_min_bin, fd_max_bin, N_bins+1);
bin_centers  = (bin_edges(1:end-1) + bin_edges(2:end)) / 2;
t_edges      = linspace(0, flight_time, N_time_slots+1);
t_centers    = (t_edges(1:end-1) + t_edges(2:end)) / 2;
dt_slot      = flight_time / N_time_slots;

fprintf('  Doppler range : ±%.0f Hz  |  Bin width : %.1f Hz\n', fd_max_bin, bin_width);
fprintf('  Bins          : %d freq × %d time\n\n', N_bins, N_time_slots);

% Initialise bin matrix at noise power (so colorbar is anchored to noise floor)
bin_Pr_W  = Pn_W * ones(N_time_slots, N_bins);
bin_count = zeros(N_time_slots, N_bins);

get_ts = @(t)  max(1, min(N_time_slots, floor(t  / dt_slot)    + 1));
get_b  = @(fd) max(1, min(N_bins,       floor((fd - fd_min_bin) / bin_width) + 1));

fprintf('  Accumulating 8 blades into bins...\n');

for i = 1:N_plot
    if ~valid_step(i), continue; end
    ts = get_ts(t_plot(i));
    for p = 1:4
        for bl = 1:2
            fd_bl = fd_blade(p, bl, i);
            if fd_bl < fd_min_bin || fd_bl > fd_max_bin, continue; end
            b = get_b(fd_bl);
            bin_Pr_W(ts, b)  = bin_Pr_W(ts, b)  + Pr_blade_W(p, bl, i);
            bin_count(ts, b) = bin_count(ts, b) + 1;
        end
    end
end

% Convert entire bin matrix to dBW — initialised bins are already at Pn_W
bin_Pr_dB  = 10*log10(bin_Pr_W);
bin_Pr_min = Pn_dB;
bin_Pr_max = max(bin_Pr_dB(:));

fprintf('  Occupied bins : %d / %d  |  Peak : %.2f dBW\n\n', ...
        sum(bin_count(:) > 0), N_time_slots*N_bins, bin_Pr_max);

%% ═══════════════════════════════════════════════════════════════════════════
%  FIGURES
%% ═══════════════════════════════════════════════════════════════════════════

%% ─── FIGURE 1: BINNED TIME-DOPPLER MAP ──────────────────────────────────────
cmap_bin   = jet(256);
c_norm_mat = (bin_Pr_dB - bin_Pr_min) ./ (bin_Pr_max - bin_Pr_min + eps);
c_norm_mat = max(0, min(1, c_norm_mat));
c_idx_mat  = max(1, min(256, round(c_norm_mat*255) + 1));

fig1 = figure('Color','w','Position',[50 50 1500 750]);
ax1  = axes('Parent',fig1);
hold(ax1,'on');

for ts = 1:N_time_slots
    tL = t_edges(ts);   tR = t_edges(ts+1);
    for b = 1:N_bins
        fB = bin_edges(b);   fT = bin_edges(b+1);
        fill(ax1, [tL tR tR tL], [fB fB fT fT], ...
             cmap_bin(c_idx_mat(ts,b), :), 'EdgeColor','none');
    end
end



yline(ax1, 0,           'w--','LineWidth',2.0);
xline(ax1, flight_time, 'w--','LineWidth',1.8);
text(ax1, flight_time*0.01, fd_max_bin*0.93, ...
     sprintf('Noise Floor = %.1f dBW', Pn_dB), ...
     'Color',[1 0.4 0.4],'FontSize',10,'FontWeight','bold');

scatter(ax1, t_centers(1), bin_centers(1), 1, bin_Pr_min, 'filled','Visible','off');
scatter(ax1, t_centers(end), bin_centers(end), 1, bin_Pr_max, 'filled','Visible','off');
colormap(ax1, jet(256));
cb1 = colorbar(ax1);
caxis(ax1, [bin_Pr_min, bin_Pr_max]);
ylabel(cb1,'Received Power P_r (dBW)','FontSize',11,'FontWeight','bold');

tick_step = max(500, round(fd_max_bin/5/500)*500);
yticks(ax1, fd_min_bin:tick_step:fd_max_bin);
ax1.YAxis.Exponent = 0;

xlabel(ax1,'Time (s)','FontSize',13,'FontWeight','bold');
ylabel(ax1,'Doppler Frequency  f_d (Hz)','FontSize',13,'FontWeight','bold');
title(ax1, ...
    {sprintf('Propeller Micro-Doppler — Binned Time-Doppler Map | %d bins × %d slots', N_bins, N_time_slots); ...
     sprintf('v=%.0f m/s | RPM=%d | Blade=%.0f mm | Bin=%.1f Hz | CST RCS + Attitude', ...
     target_speed, propeller_rpm, blade_length*1000, bin_width)}, ...
    'FontSize',12,'FontWeight','bold');
xlim(ax1,[0 flight_time]);  ylim(ax1,[fd_min_bin fd_max_bin]);
box(ax1,'on');  set(ax1,'FontSize',11,'Layer','top');
hold(ax1,'off');

%% ─── FIGURE 2: PPI RADAR DISPLAY ────────────────────────────────────────────
Rmax = 4500;   Nr = 400;   Nth = 1440;
R_vec  = linspace(0, Rmax, Nr);
RA_vec = linspace(0, 360, Nth);

[RA_grid, R_grid] = meshgrid(RA_vec, R_vec);
X_grid = R_grid .* sind(RA_grid);
Y_grid = R_grid .* cosd(RA_grid);
Pr_display_dB = Pn_dB * ones(Nr, Nth);

rotation_rpm    = 100;
rotation_period = 60 / rotation_rpm;
rotation_rate   = 360 / rotation_period;

fprintf('  Running PPI simulation...\n');

dt_ppi   = (360/Nth / rotation_rate) / 2;
time_ppi = 0 : dt_ppi : flight_time;

for step = 1:length(time_ppi)
    t_c = time_ppi(step);

    % Find nearest pre-computed time sample
    [~, qi] = min(abs(t_plot - t_c));
    if ~valid_step(qi), continue; end

    xi = xt_v(qi);   yi = yt_v(qi);   Rpl = Rpl_v(qi);
    if Rpl < 10, continue; end

    % Check if target is within the antenna beam
    ant_az  = mod(rotation_rate * t_c, 360);
    tgt_az  = mod(atan2d(xi, yi), 360);
    delta_az = mod(ant_az - tgt_az + 180, 360) - 180;
    if abs(delta_az) > 90, continue; end

    u_az = pi * Da * sind(delta_az);
    g_az = (abs(u_az) < 1e-9) + (abs(u_az) >= 1e-9) * (sin(u_az)/u_az)^2;
    if g_az < 1e-12, continue; end

    % Incoherent sum of all 8 blades at this time step
    Pr_comb_W = sum(Pr_blade_W(:, :, qi), 'all');
    Pr_comb_dB = 10*log10(max(Pr_comb_W, Pn_W));

    % Apply azimuth gain factor for PPI display
    Pr_scan_dB = max(Pr_comb_dB + 10*log10(g_az), Pn_dB);

    [~, ia] = min(abs(RA_vec - ant_az));
    [~, ir] = min(abs(R_vec  - Rpl));
    ri = max(1, ir-3) : min(Nr, ir+3);
    Pr_display_dB(ri, ia) = max(Pr_display_dB(ri, ia), Pr_scan_dB);
end

fprintf('  PPI complete.\n\n');

fig2 = figure('Color','w','Position',[70 70 1200 950]);
surf(X_grid/1000, Y_grid/1000, zeros(size(X_grid)), Pr_display_dB, ...
     'EdgeColor','none','FaceColor','interp');
view(2);  hold on;  axis equal;
colormap(jet(256));
caxis([Pn_dB-3, max(Pr_display_dB(:))]);
cb2 = colorbar;
ylabel(cb2,'Received Power (dBW)','Color','k','FontSize',12,'FontWeight','bold');
set(cb2,'Color','k');
xlabel('X (km) →  East', 'Color','k','FontSize',14,'FontWeight','bold');
ylabel('Y (km) →  North','Color','k','FontSize',14,'FontWeight','bold');
set(gca,'Color','w','XColor','k','YColor','k','FontSize',12);
grid on;  set(gca,'GridColor','w','GridAlpha',0.3);
plot3([-Rmax Rmax]/1000, [0 0],             [1 1],'w-','LineWidth',1.5);
plot3([0 0],             [-Rmax Rmax]/1000, [1 1],'w-','LineWidth',1.5);
plot3(0,0,2,'wo','MarkerSize',16,'MarkerFaceColor','w','LineWidth',2);
text(0.12,-0.15,2,'RADAR','Color','w','FontSize',11,'FontWeight','bold');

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


title({'Radar PPI Display'}, ...
      'Color', 'k', 'FontSize', 16, 'FontWeight', 'bold');

xlim([-Rmax Rmax]/1000);  ylim([-Rmax Rmax]/1000);

%% ─── FIGURE 3: CONTINUOUS MICRO-DOPPLER ─────────────────────────────────────
Pr_blade_dB = 10*log10(Pr_blade_W);
Pr_cmin = Pn_dB;
Pr_cmax = max(Pr_blade_dB(:));
cmap_c  = jet(256);

fig3 = figure('Color','w','Position',[90 90 1600 880]);
ax3  = axes('Parent',fig3);
hold(ax3,'on');

for p = 1:4
    for bl = 1:2
        fdt = squeeze(fd_blade(p, bl, :))';
        Prt = squeeze(Pr_blade_dB(p, bl, :))';

        for seg = 1:N_plot-1
            if ~valid_step(seg) || ~valid_step(seg+1), continue; end
            cn   = max(0, min(1, (mean([Prt(seg),Prt(seg+1)]) - Pr_cmin) / (Pr_cmax - Pr_cmin + eps)));
            cidx = max(1, min(256, round(cn*255)+1));
            plot(ax3, [t_plot(seg), t_plot(seg+1)], ...
                      [fdt(seg),    fdt(seg+1)], ...
                 '-', 'Color', cmap_c(cidx,:), 'LineWidth', 1.3);
        end
    end
end

fd_ylim = (fd_body_max + fd_blade_amp) * 1.15;
xlim(ax3, [0, flight_time]);
ylim(ax3, [-fd_ylim, fd_ylim]);

yline(ax3, 0,           'k--','LineWidth',2.0);
xline(ax3, flight_time, 'b--','LineWidth',1.5);

% Colorbar anchor (invisible scatter)
t_dummy  = linspace(0, flight_time, 100);
fd_dummy = linspace(-fd_ylim, fd_ylim, 100);
sc = scatter(ax3, t_dummy, fd_dummy, 1, linspace(Pr_cmin, Pr_cmax, 100), 'filled');
sc.Visible = 'off';
colormap(ax3, jet(256));
cb3 = colorbar(ax3);
caxis(ax3, [Pr_cmin, Pr_cmax]);
ylabel(cb3,'Received Power P_r (dBW)','FontSize',12,'FontWeight','bold');

text(ax3, flight_time*0.01,  fd_ylim*0.93, ...
     sprintf('Noise Floor = %.1f dBW', Pn_dB), 'Color',[0.75 0 0],'FontSize',10,'FontWeight','bold');
text(ax3, flight_time*0.01, -fd_ylim*0.93, ...
     sprintf('RPM=%d | Blade=%.0fmm | \\lambda=%.1fmm | CST RCS + Attitude', ...
     propeller_rpm, blade_length*1000, lambda*1e3), 'Color',[0.2 0.2 0.2],'FontSize',9);

h_blade = plot(ax3, NaN, NaN, '-', 'Color',[0 0.45 0.9],'LineWidth',1.3);
legend(ax3, h_blade, sprintf('Micro-Doppler — 4×2 blades (CST RCS, RPM=%d)', propeller_rpm), ...
       'Location','northeast','FontSize',11,'Box','on','Color',[1 1 1 0.9]);

xlabel(ax3,'Time (s)','FontSize',14,'FontWeight','bold');
ylabel(ax3,'Doppler Frequency  f_d (Hz)','FontSize',14,'FontWeight','bold');
title(ax3, ...
    {sprintf('Propeller Micro-Doppler (Continuous) | f=%.0f GHz | v=%.0f m/s | CST RCS + Attitude', ...
             f/1e9, target_speed); ...
     sprintf('Body f_d max=±%.0f Hz | Micro-Doppler ±%.0f Hz | Blade=%d mm | Colour = P_r (dBW)', ...
             fd_body_max, fd_blade_amp, round(blade_length*1000))}, ...
    'FontSize',13,'FontWeight','bold');
grid(ax3,'on');  box(ax3,'on');
set(ax3,'FontSize',12,'Layer','top');
hold(ax3,'off');

%% ─── FIGURE 4: MICRO-DOPPLER AMPLITUDE vs TIME (new) ────────────────────────

fd_max_step = zeros(1, N_plot);
Pr_max_step = zeros(1, N_plot);   % [dBW]
for i = 1:N_plot
    if ~valid_step(i), continue; end
    fd_max_step(i) = max(abs(fd_blade(:,:,i)), [], 'all');
    Pr_max_step(i) = 10*log10(max(Pr_blade_W(:,:,i), [], 'all'));
end

fig4 = figure('Color','w','Position',[110 110 1400 500]);

ax4a = subplot(2,1,1,'Parent',fig4);
plot(ax4a, t_plot(valid_step), fd_max_step(valid_step), 'b-','LineWidth',1.5);
hold(ax4a,'on');
yline(ax4a, fd_blade_amp, 'r--','LineWidth',1.2);
text(ax4a, t_plot(end)*0.01, fd_blade_amp*1.05, ...
     sprintf('Theoretical peak = ±%.0f Hz', fd_blade_amp), 'Color','r','FontSize',9);
ylabel(ax4a,'Peak |f_d| (Hz)','FontSize',11,'FontWeight','bold');
title(ax4a,'Propeller Peak Micro-Doppler Along Flight Path (max over 8 blades)', ...
      'FontSize',12,'FontWeight','bold');
xlim(ax4a,[0 flight_time]);  grid(ax4a,'on');  set(ax4a,'FontSize',10);

ax4b = subplot(2,1,2,'Parent',fig4);
plot(ax4b, t_plot(valid_step), Pr_max_step(valid_step), 'm-','LineWidth',1.5);
hold(ax4b,'on');
yline(ax4b, Pn_dB, 'k--','LineWidth',1.2);
text(ax4b, t_plot(end)*0.01, Pn_dB + 0.5, ...
     sprintf('Noise floor = %.1f dBW', Pn_dB), 'Color','k','FontSize',9);
xlabel(ax4b,'Time (s)','FontSize',11,'FontWeight','bold');
ylabel(ax4b,'Max P_r (dBW)','FontSize',11,'FontWeight','bold');
title(ax4b,'Received Power (best blade) — Effect of CST Aspect-Angle-Dependent RCS', ...
      'FontSize',12,'FontWeight','bold');
xlim(ax4b,[0 flight_time]);  grid(ax4b,'on');  set(ax4b,'FontSize',10);

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 10 — POWER SUMMARY
%  ───────────────────────────────────────────────────────────────────────────

Pr_all_valid = Pr_blade_W(:,:,valid_step);
Pr_max_single_dB   = max(10*log10(Pr_all_valid(:)));

Pr_comb_per_step   = squeeze(sum(sum(Pr_blade_W,1),2));
Pr_max_comb_dB     = 10*log10(max(Pr_comb_per_step(valid_step)));

fprintf('══════════════════════════════════════════════════════════════\n');
fprintf('  POWER SUMMARY — PROPELLERS ONLY (CST RCS + Attitude)\n');
fprintf('══════════════════════════════════════════════════════════════\n');
fprintf('  Propellers            : 4  (2 blades each = 8 blades total)\n');
fprintf('  RPM                   : %d\n', propeller_rpm);
fprintf('  Blade radius          : %.0f mm\n', blade_length*1000);
fprintf('  Peak fd (theory)      : ±%.1f Hz\n', fd_blade_amp);
fprintf('  ─────────────────────────────────────────────────────────\n');
fprintf('  Max Pr (single blade) : %.2f dBW\n', Pr_max_single_dB);
fprintf('  Max Pr (8 combined)   : %.2f dBW\n', Pr_max_comb_dB);
fprintf('  Noise floor           : %.2f dBW\n', Pn_dB);
fprintf('  Peak SNR (single)     : %.2f dB\n',  Pr_max_single_dB - Pn_dB);
fprintf('  Peak SNR (combined)   : %.2f dB\n',  Pr_max_comb_dB   - Pn_dB);
fprintf('  Max binned power      : %.2f dBW\n', bin_Pr_max);
fprintf('  Dynamic range (bins)  : %.2f dB\n',  bin_Pr_max - Pn_dB);
fprintf('  Bin width             : %.1f Hz\n',  bin_width);
fprintf('  Occupied bins         : %d / %d\n',  ...
        sum(bin_count(:) > 0), N_time_slots*N_bins);
fprintf('══════════════════════════════════════════════════════════════\n');

%% ═══════════════════════════════════════════════════════════════════════════
%  LOCAL FUNCTIONS
%% ═══════════════════════════════════════════════════════════════════════════

function [theta_cst, phi_cst] = world_to_cst_angles(xt, yt, zt, hr, vx, vy, pitch_r, roll_r)

    Vgx = -xt;
    Vgy = -yt;
    Vgz = hr - zt;
    R   = sqrt(Vgx^2 + Vgy^2 + Vgz^2);

    if R < 1e-6
        theta_cst = 90;   phi_cst = 0;   return;
    end

    % Step 2: Yaw — align with drone heading ψ = atan2(vy, vx)
    psi = atan2(vy, vx);
    cp  = cos(psi);   sp = sin(psi);

    V1x =  Vgx*cp + Vgy*sp;
    V1y = -Vgx*sp + Vgy*cp;
    V1z =  Vgz;

    % Step 3: Pitch — rotate about body Y-axis
    cp2 = cos(pitch_r);   sp2 = sin(pitch_r);

    V2x =  V1x*cp2 + V1z*sp2;
    V2y =  V1y;
    V2z = -V1x*sp2 + V1z*cp2;

    % Step 4: Roll — rotate about body X-axis
    cr = cos(roll_r);   sr = sin(roll_r);

    Vbx =  V2x;
    Vby =  V2y*cr - V2z*sr;
    Vbz =  V2y*sr + V2z*cr;

    % Step 5: Convert to CST spherical angles
    theta_cst = acosd(max(-1, min(1, Vbz / R)));   % [°]  0 … 180
    phi_cst   = mod(atan2d(Vby, Vbx), 360);         % [°]  0 … 360
end