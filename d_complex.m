
clear; clc; close all;
hr = 150;
zt_start = 250;
sigma = 10;

Pt = 25e3;
f = 9e9;
c = 3e8;
lambda = c/f;
k0 = 2*pi/lambda;

Gdash = 1000;
D_az = 4.0;
D_el = 0.3;
Da = D_az/lambda;
De = D_el/lambda;

Gamma = -0.7;

tau = 120e-9;
B = 1/tau;
kB = 1.38e-23; T = 290;
Pn = kB * T * B;
Pn_dB = 10*log10(Pn);

%% DEFINE COMPLEX PATH USING WAYPOINTS

% Define waypoints that the target passes through
waypoints_x = [1000, 800, 400, 0, -300, -600, -400, -200, -500, -800, -3000];
waypoints_y = [1000, 1400, 1600, 1200, 800, 500, 200, -200, -600, -800, -2000];


% Target speed (constant magnitude, direction changes along path)
target_speed = 40;   

% Parameter t_param goes from 0 to 1
num_waypoints = length(waypoints_x);
t_param_wp = linspace(0, 1, num_waypoints);
% Fine resolution for smooth curve
N_path = 5000;
t_param_fine = linspace(0, 1, N_path);

% Spline interpolation through waypoints
path_x = spline(t_param_wp, waypoints_x, t_param_fine);
path_y = spline(t_param_wp, waypoints_y, t_param_fine);
% Calculate path length 
dx_path = diff(path_x);
dy_path = diff(path_y);
ds_path = sqrt(dx_path.^2 + dy_path.^2);       % segment lengths
s_cumulative = [0, cumsum(ds_path)];              % cumulative distance
total_path_length = s_cumulative(end);

% Total time for target to traverse the path
trajectory_time = total_path_length / target_speed;

% Calculate velocity vector at each point (TANGENT to curve)
% v = ds/dt = (dx/ds, dy/ds) × |v|
% dx/ds and dy/ds give the unit tangent vector
vx_path = zeros(1, N_path);
vy_path = zeros(1, N_path);
for i = 1:N_path
    if i == 1
        dx_ds = path_x(2) - path_x(1);
        dy_ds = path_y(2) - path_y(1);
    elseif i == N_path
        dx_ds = path_x(end) - path_x(end-1);
        dy_ds = path_y(end) - path_y(end-1);
    else
        dx_ds = path_x(i+1) - path_x(i-1);
        dy_ds = path_y(i+1) - path_y(i-1);
    end
    
    % Normalize to get unit tangent, then multiply by speed
    tangent_length = sqrt(dx_ds^2 + dy_ds^2);
    vx_path(i) = target_speed * dx_ds / tangent_length;
    vy_path(i) = target_speed * dy_ds / tangent_length;
end
fprintf('    COMPLEX PATH PARAMETERS\n');
fprintf('Start:             (%.0f, %.0f) m\n', path_x(1), path_y(1));
fprintf('End:               (%.0f, %.0f) m\n', path_x(end), path_y(end));
fprintf('Total path length: %.1f m\n', total_path_length);
fprintf('Target speed:      %.1f m/s (constant magnitude)\n', target_speed);
fprintf('Total flight time: %.2f seconds\n', trajectory_time);
fprintf('Path points:       %d\n', N_path);

%% ================= RADAR ROTATION =================
rotation_rpm = 20;
rotation_period = 60 / rotation_rpm;
rotation_rate = 360 / rotation_period;

num_rotations = ceil(trajectory_time / rotation_period);
total_sim_time = num_rotations * rotation_period;

fprintf('    RADAR ROTATION\n');
fprintf('Rotation:          %d RPM (%.1f s period)\n', rotation_rpm, rotation_period);
fprintf('Rotations needed:  %d\n', num_rotations);

Rmax = 4000;
Nr = 400;
Nth = 1440;

R_vec = linspace(0, Rmax, Nr);
RA_vec = linspace(0, 360, Nth);
[RA_grid, R_grid] = meshgrid(RA_vec, R_vec);
RA_rad = deg2rad(RA_grid);
X_grid = R_grid .* sin(RA_rad);
Y_grid = R_grid .* cos(RA_rad);
Pr_display_dB = Pn_dB * ones(Nr, Nth);

%% ================= TIME STEP =================
angle_resolution = 360 / Nth;
dt = (angle_resolution / rotation_rate) / 2;
time_vec = 0:dt:total_sim_time;
num_steps = length(time_vec);

detect_log = [];

for step = 1:num_steps
    
    t_current = time_vec(step);
    
    %% ========== TARGET POSITION ON COMPLEX PATH ==========
    % How far along the path has the target traveled?
    distance_traveled = target_speed * t_current;
    
    if distance_traveled >= total_path_length
        % Target has reached the end
        xt = path_x(end);
        yt = path_y(end);
        vx_now = vx_path(end);
        vy_now = vy_path(end);
        in_flight = false;
    else
        % Find which segment of the path we are on
        idx = find(s_cumulative <= distance_traveled, 1, 'last');
        if idx >= N_path
            idx = N_path - 1;
        end
        % Fraction within this segment
        if idx < N_path
            frac = (distance_traveled - s_cumulative(idx)) / ...
                   (s_cumulative(idx+1) - s_cumulative(idx) + eps);
            frac = min(max(frac, 0), 1);
            
            xt = path_x(idx) + frac * (path_x(idx+1) - path_x(idx));
            yt = path_y(idx) + frac * (path_y(idx+1) - path_y(idx));
            
            % Interpolate velocity (tangent to curve at this point)
            vx_now = vx_path(idx) + frac * (vx_path(idx+1) - vx_path(idx));
            vy_now = vy_path(idx) + frac * (vy_path(idx+1) - vy_path(idx));
            
            % Renormalize velocity to maintain constant speed
            v_mag = sqrt(vx_now^2 + vy_now^2);
            vx_now = target_speed * vx_now / v_mag;
            vy_now = target_speed * vy_now / v_mag;
        else
            xt = path_x(end);
            yt = path_y(end);
            vx_now = vx_path(end);
            vy_now = vy_path(end);
        end
        in_flight = true;
    end
    
    zt = zt_start;
    
    %% ========== RANGE ==========
    R_planar = sqrt(xt^2 + yt^2);
    if R_planar < 10, continue; end
    
    R_slant = sqrt(xt^2 + yt^2 + (zt - hr)^2);
    elevation = atand((zt - hr) / R_planar);
    
    % LOS unit vector (pink dashed line)
    los_x = xt / R_planar;
    los_y = yt / R_planar;
    
    % cos(θ) using dot product with CURRENT velocity direction
    cos_theta_val = (vx_now * los_x + vy_now * los_y) / target_speed;
    cos_theta_val = max(-1, min(1, cos_theta_val));  % clamp for safety
    sin_theta_val = sqrt(max(0, 1 - cos_theta_val^2));
    theta_val = acosd(cos_theta_val);
    
    % FACTORIZE velocity
    v_radial = target_speed * cos_theta_val;       % Component 2: |v|cos(θ)
    v_tangential = target_speed * sin_theta_val;   % Component 1: |v|sin(θ)
    
    % DOPPLER frequency
    f_doppler = -(2 / lambda) * v_radial;
    
    antenna_angle = mod(rotation_rate * t_current, 360);
    
    theta_target = atan2d(xt, yt);
    if theta_target < 0
        theta_target = theta_target + 360;
    end
    
    delta_az = mod(antenna_angle - theta_target + 180, 360) - 180;
    
    if abs(delta_az) > 90
        continue;
    end
    
    % Azimuth gain
    u_az = pi * Da * sind(delta_az);
    if abs(u_az) < 1e-6
        G_az = 1.0;
    else
        G_az = (sin(u_az) / u_az)^2;
    end
    
    if G_az < 1e-12
        continue;
    end
    
    % Elevation gain
    u_el = pi * De * sind(elevation);
    if abs(u_el) < 1e-6
        G_el = 1.0;
    else
        G_el = (sin(u_el) / u_el)^2;
    end
    
    % Two-ray propagation
    dd = sqrt(R_planar^2 + (zt - hr)^2);
    di = sqrt(R_planar^2 + (zt + hr)^2);
    Ed = (1/dd) * exp(-1j*k0*dd);
    Ei = Gamma * (1/di) * exp(-1j*k0*di);
    F_amp = abs(Ed + Ei) / abs(Ed);
    Fpow4 = F_amp^4;
    
    % Radar equation
    G_total = Gdash * G_az * G_el;
    Pr = (Pt * G_total^2 * lambda^2 * sigma * Fpow4) / ((4*pi)^3 * R_slant^4);
    Pr_dB = max(10*log10(Pr + eps), Pn_dB);
    
    % Update PPI display
    [~, idx_angle] = min(abs(RA_vec - antenna_angle));
    [~, idx_range] = min(abs(R_vec - R_planar));
    range_width = 3;
    r_indices = max(1, idx_range-range_width) : min(Nr, idx_range+range_width);
    Pr_display_dB(r_indices, idx_angle) = max(Pr_display_dB(r_indices, idx_angle), Pr_dB);
    
    % Log detection
    if in_flight && Pr_dB > Pn_dB + 3
        detect_log(end+1, :) = [t_current, xt, yt, R_slant, ...
            theta_val, cos_theta_val, v_radial, v_tangential, ...
            f_doppler, Pr_dB, vx_now, vy_now];
    end
end

fprintf('Simulation complete!\n\n');

%% RADAR PPI DISPLAY (CLEAN - same orientation style)

figure('Color', 'w', 'Position', [50 50 1200 950]);

surf(X_grid/1000, Y_grid/1000, zeros(size(X_grid)), Pr_display_dB, ...
     'EdgeColor', 'none', 'FaceColor', 'interp');
view(2);
hold on;
axis equal;

colormap(jet(256));
caxis([Pn_dB - 3, max(Pr_display_dB(:))]);

cb = colorbar;
ylabel(cb, 'Received Power (dBW)', 'Color', 'k', 'FontSize', 12, 'FontWeight', 'bold');
set(cb, 'Color', 'k');

% Axis labels
hx = xlabel('X (km) \rightarrow East', 'Color', 'k', 'FontSize', 14, 'FontWeight', 'bold');
hy = ylabel('Y (km) \rightarrow North', 'Color', 'k', 'FontSize', 14, 'FontWeight', 'bold');

% Move axis labels slightly away so they do not clash with compass labels
set(hx, 'Units', 'normalized', 'Position', [0.5 -0.10 0]);
set(hy, 'Units', 'normalized', 'Position', [-0.07 0.5 0]);

% Appearance
set(gca, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'FontSize', 12);
grid on;
set(gca, 'GridColor', 'k', 'GridAlpha', 0.3, 'LineWidth', 0.5);

% Crosshairs
plot3([-Rmax Rmax]/1000, [0 0], [1 1], 'w-', 'LineWidth', 1.5);
plot3([0 0], [-Rmax Rmax]/1000, [1 1], 'w-', 'LineWidth', 1.5);

% Radar marker
plot3(0, 0, 2, 'wo', 'MarkerSize', 16, 'MarkerFaceColor', 'w', 'LineWidth', 2);
text(0.12, -0.15, 2, 'RADAR', 'Color', 'w', 'FontSize', 11, ...
     'FontWeight', 'bold', 'BackgroundColor', 'k');

% Title (same orientation style)
title({'PPI Display of the Target Trajectory'}, ...
      'Color', 'k', 'FontSize', 16, 'FontWeight', 'bold');

% Direction labels
label_r = 0.85 * Rmax / 1000;
dir_fs  = 12;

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

xlim([-Rmax Rmax]/1000);
ylim([-Rmax Rmax]/1000);


% Start label only
text(waypoints_x(1)/1000 + 0.12, waypoints_y(1)/1000 + 0.10, 2, 'START', ...
     'Color', 'w', 'FontSize', 11, 'FontWeight', 'bold', ...
     'BackgroundColor', 'k', ...
     'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');

% Finish label only
text(waypoints_x(end)/1000 + 0.22, waypoints_y(end)/1000 - 0.18, 2, 'FINISH', ...
     'Color', 'w', 'FontSize', 11, 'FontWeight', 'bold', ...
     'BackgroundColor', 'k', ...
     'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
%% DETECTION ANALYSIS
if ~isempty(detect_log)
    
    fprintf('RADAR DETECTED THE TARGET! ✓\n');
    fprintf('Total detections: %d\n\n', size(detect_log, 1));
    
    fprintf('══════════════════════════════════════════════════════════════════════════════════════\n');
    fprintf('%-6s | %-8s | %-8s | %-8s | %-7s | %-8s | %-8s | %-10s | %-12s | %-8s\n', ...
        't(s)', 'x(m)', 'y(m)', 'R(m)', 'θ(°)', ...
        'vx', 'vy', 'v_rad', 'f_d(Hz)', 'Pr(dBW)');
    fprintf('══════════════════════════════════════════════════════════════════════════════════════\n');
    
    num_print = min(size(detect_log, 1), 25);
    step_print = max(1, floor(size(detect_log, 1) / num_print));
    
    for k = 1:step_print:size(detect_log, 1)
        fprintf('%-6.2f | %-8.0f | %-8.0f | %-8.1f | %-7.1f | %-8.1f | %-8.1f | %-10.1f | %-12.1f | %-8.2f\n', ...
            detect_log(k,1), detect_log(k,2), detect_log(k,3), ...
            detect_log(k,4), detect_log(k,5), detect_log(k,11), ...
            detect_log(k,12), detect_log(k,7), detect_log(k,9), detect_log(k,10));
    end
    
    fprintf('══════════════════════════════════════════════════════════════════════════════════════\n\n');
    
    fprintf('SUMMARY:\n');
    fprintf('  Detections:          %d\n', size(detect_log, 1));
    fprintf('  Range:               %.1f to %.1f m\n', min(detect_log(:,4)), max(detect_log(:,4)));
    fprintf('  Max Doppler (+):     %.1f Hz\n', max(detect_log(:,9)));
    fprintf('  Min Doppler (-):     %.1f Hz\n', min(detect_log(:,9)));
    fprintf('  Max received power:  %.2f dBW\n', max(detect_log(:,10)));
    fprintf('  Peak SNR:            %.2f dB\n', max(detect_log(:,10)) - Pn_dB);
    
 
end


% Calculate Doppler at every point along the path (not just detected points)
fd_path = zeros(1, N_path);
range_path = zeros(1, N_path);

for i = 1:N_path
    
    % Position on path
    xt_i = path_x(i);
    yt_i = path_y(i);
    
    % Range from radar to target
    R_i = sqrt(xt_i^2 + yt_i^2);
    range_path(i) = R_i;
    
    if R_i < 10
        fd_path(i) = 0;
        continue;
    end
    
    % LOS unit vector (pink dashed line)
    los_x = xt_i / R_i;
    los_y = yt_i / R_i;
    
    % Velocity at this point (tangent to curve)
    vx_i = vx_path(i);
    vy_i = vy_path(i);
    
    % cos(θ) using dot product
    cos_theta_i = (vx_i * los_x + vy_i * los_y) / target_speed;
    cos_theta_i = max(-1, min(1, cos_theta_i));
    
    % Component 2 (RADIAL) = |v|cos(θ) → causes Doppler
    v_radial_i = target_speed * cos_theta_i;
    
    % Doppler frequency
    fd_path(i) = -(2 / lambda) * v_radial_i;
    
end

% Plot Doppler vs path distance
figure('Color', 'w', 'Position', [100, 100, 800, 500]);

plot(s_cumulative, fd_path, 'r-', 'LineWidth', 2.5);
hold on; grid on; box on;

yline(0, 'k-', 'LineWidth', 1);

xlabel('Path Distance (m)', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('Doppler Frequency (Hz)', 'FontSize', 14, 'FontWeight', 'bold');
title('Doppler Frequency vs Range for Target 1', ...
    'FontSize', 13, 'FontWeight', 'bold');

xlim([0, total_path_length]);
max_fd = max(abs(fd_path));
ylim([-max_fd * 1.15, max_fd * 1.15]);






