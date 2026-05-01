%% Drone Propeller Doppler — Velocity Factorization

clear; clc; close all;

%% ================= RADAR PARAMETERS =================
f_radar = 9e9;
c       = 3e8;
lambda  = c / f_radar;

%% ================= DRONE WAYPOINT PATH =================
waypoints_x = [1000, 800, 400,    0, -300, -600, -400, -200, -500, -800, -3000];
waypoints_y = [1000, 1400, 1600, 1200, 800,  500,  200, -200, -600, -800, -2000];

drone_speed = 40;          % constant mission speed (m/s)

% Spline-interpolate the waypoints to a fine grid
N_path  = 5000;
t_param = 1:length(waypoints_x);
t_fine  = linspace(1, length(waypoints_x), N_path);
path_x  = interp1(t_param, waypoints_x, t_fine, 'spline');
path_y  = interp1(t_param, waypoints_y, t_fine, 'spline');

% Cumulative arc length along the path
ds_seg          = sqrt(diff(path_x).^2 + diff(path_y).^2);
arc_length      = [0, cumsum(ds_seg)];
path_length     = arc_length(end);
trajectory_time = path_length / drone_speed;

% Unit-tangent vector along the path (defines instantaneous heading)
dx_ds = gradient(path_x) ./ gradient(arc_length);
dy_ds = gradient(path_y) ./ gradient(arc_length);
n_ds  = sqrt(dx_ds.^2 + dy_ds.^2);
dx_ds = dx_ds ./ n_ds;
dy_ds = dy_ds ./ n_ds;

%% ================= PROPELLER PARAMETERS =================
prop_rpm     = 4000;
prop_omega   = 2 * pi * prop_rpm / 60;
blade_length = 0.08;
v_tip        = prop_omega * blade_length;

%% ================= 4-PROPELLER LAYOUT =================

n_props        = 4;
n_blades       = 2;
n_total        = n_props * n_blades;            % 8 blade tips
arm_length     = 0.16;                          % rotor offset from body centre [m]
arm_angles_deg = [45, 135, 225, 315];           % body-frame arm bearings [deg]
spin_dir       = [+1, -1, +1, -1];              % alternating CW / CCW
phi0_props     = [0, pi/4, pi/2, 3*pi/4];       % independent phase offsets [rad]

fprintf('════════════════════════════════════════════════════════\n');
fprintf('    PARAMETERS  —  4 PROPELLERS x 2 BLADES = 8 BLADE TIPS\n');
fprintf('════════════════════════════════════════════════════════\n');
fprintf('Radar frequency:    %.2f GHz\n', f_radar/1e9);
fprintf('Wavelength:         %.6f m\n', lambda);
fprintf('Drone speed:        %.1f m/s\n', drone_speed);
fprintf('# waypoints:        %d\n', length(waypoints_x));
fprintf('Path length:        %.1f m\n', path_length);
fprintf('Flight time:        %.2f seconds\n', trajectory_time);
fprintf('Propeller RPM:      %d\n', prop_rpm);
fprintf('Blade length:       %.2f m\n', blade_length);
fprintf('Tip speed:          %.2f m/s\n', v_tip);
fprintf('Max blade f_d:      %.2f Hz\n', 2 * v_tip / lambda);
fprintf('Arm length:         %.2f m\n', arm_length);
fprintf('Arm angles (deg):   [%s]\n', num2str(arm_angles_deg));
fprintf('Spin pattern:       [%s]\n', num2str(spin_dir));
fprintf('════════════════════════════════════════════════════════\n\n');

%% ================= TIME ARRAY =================
blade_period         = 60 / prop_rpm;
samples_per_rotation = 100;
dt                   = blade_period / samples_per_rotation;

t = 0:dt:trajectory_time;
N = length(t);

fprintf('Blade period:       %.5f seconds\n', blade_period);
fprintf('Time step:          %.6f seconds\n', dt);
fprintf('Total samples:      %d\n', N);
fprintf('════════════════════════════════════════════════════════\n\n');

%% ================= PRE-COMPUTE DRONE POSITION & VELOCITY =================
% Distance travelled at each time sample (clamped at end of path)
s_t = min(drone_speed * t, path_length);

% Position from arc-length parameterisation
drone_x = interp1(arc_length, path_x, s_t, 'linear');
drone_y = interp1(arc_length, path_y, s_t, 'linear');

% Instantaneous velocity vector (constant magnitude, varying direction)
vx_dir       = interp1(arc_length, dx_ds, s_t, 'linear');
vy_dir       = interp1(arc_length, dy_ds, s_t, 'linear');
vx_drone_arr = drone_speed * vx_dir;
vy_drone_arr = drone_speed * vy_dir;

% Drone heading (used to rotate the four arms into the world frame)
heading_arr = atan2(vy_drone_arr, vx_drone_arr);

%% ================= PRE-ALLOCATE DOPPLER ARRAYS =================
fd_blades   = zeros(n_total, N);   % 8 blade traces
drone_range = zeros(1, N);

%% ================= MAIN SIMULATION LOOP =================
fprintf('Simulating 8-blade Doppler along curved path...\n\n');

for i = 1:N

    %% ========== INSTANTANEOUS BODY VELOCITY ==========
    vx_drone = vx_drone_arr(i);
    vy_drone = vy_drone_arr(i);
    heading  = heading_arr(i);

    %% ========== RANGE AND LOS  (to drone centre) ==========
    R = sqrt(drone_x(i)^2 + drone_y(i)^2);
    drone_range(i) = R;

    if R < 1, continue; end

    los_x = drone_x(i) / R;
    los_y = drone_y(i) / R;

    %% ========== BLADE DOPPLER  —  4 props x 2 blades = 8 tips ==========
    blade_idx = 0;
    for p = 1:n_props
        for b = 1:n_blades
            blade_idx = blade_idx + 1;

            % Blade angle  (spin direction, phase offset, blade index)
            angle_b = spin_dir(p) * prop_omega * t(i) ...
                    + phi0_props(p) + (b-1) * pi;

            % Blade-tip rotational velocity (tangential, rate r*omega)
            vrot_x = -blade_length * prop_omega * spin_dir(p) * sin(angle_b);
            vrot_y =  blade_length * prop_omega * spin_dir(p) * cos(angle_b);

            % Total tip velocity = body translation + rotation
            v_total_x = vx_drone + vrot_x;
            v_total_y = vy_drone + vrot_y;

            % Radial component → Doppler
            v_radial = v_total_x * los_x + v_total_y * los_y;
            fd_blades(blade_idx, i) = -(2 / lambda) * v_radial;
        end
    end

end

fprintf('Simulation complete!\n\n');

%% ================= COLOUR / LEGEND SETUP =================
colors = lines(n_total);
legend_str = cell(1, n_total);
k = 0;
for p = 1:n_props
    for b = 1:n_blades
        k = k + 1;
        legend_str{k} = sprintf('P%d-B%d', p, b);
    end
end

%% ================= PLOT 1: FULL FLIGHT =================
figure('Color', 'w', 'Position', [50, 50, 1300, 650]);
hold on; grid on; box on;
for k = 1:n_total
    plot(t, fd_blades(k,:), '-', 'Color', colors(k,:), 'LineWidth', 0.5);
end
%yline(0, 'k--', 'LineWidth', 1);

xlabel('Time (s)', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('Doppler Frequency (Hz)', 'FontSize', 14, 'FontWeight', 'bold');
title(sprintf('Four-Propellers Micro-Doppler Frequency (Hz) vs Time (s)'))
legend(legend_str, 'Location', 'northeast', 'FontSize', 9);
xlim([0, trajectory_time]);

%% ================= PLOT 2: ZOOMED AT START =================
figure('Color', 'w', 'Position', [100, 100, 1300, 650]);
hold on; grid on; box on;

t_zoom_end = 10 * blade_period;
idx_zoom   = t >= 0 & t <= t_zoom_end;

for k = 1:n_total
    plot(t(idx_zoom), fd_blades(k, idx_zoom), '-', ...
         'Color', colors(k,:), 'LineWidth', 1.5);
end
%yline(0, 'k--', 'LineWidth', 1);

xlabel('Time (s)', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('Doppler Frequency (Hz)', 'FontSize', 14, 'FontWeight', 'bold');
title('Zoomed at START — 4 Props x 2 Blades', ...
      'FontSize', 13, 'FontWeight', 'bold');
legend(legend_str, 'Location', 'eastoutside', 'FontSize', 9);

%% ================= PLOT 3: ZOOMED AT MIDDLE =================
figure('Color', 'w', 'Position', [150, 150, 1300, 650]);
hold on; grid on; box on;

t_mid          = trajectory_time / 2;
t_zoom_start_m = t_mid - 5 * blade_period;
t_zoom_end_m   = t_mid + 5 * blade_period;
idx_zoom       = t >= t_zoom_start_m & t <= t_zoom_end_m;

for k = 1:n_total
    plot(t(idx_zoom), fd_blades(k, idx_zoom), '-', ...
         'Color', colors(k,:), 'LineWidth', 1.5);
end
%yline(0, 'k--', 'LineWidth', 1);

xlabel('Time (s)', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('Doppler Frequency (Hz)', 'FontSize', 14, 'FontWeight', 'bold');
title('Zoomed at MIDDLE — 4 Props x 2 Blades', ...
      'FontSize', 13, 'FontWeight', 'bold');
legend(legend_str, 'Location', 'eastoutside', 'FontSize', 9);

%% ================= PLOT 4: ZOOMED AT END =================
figure('Color', 'w', 'Position', [200, 200, 1300, 650]);
hold on; grid on; box on;

t_zoom_start_e = trajectory_time - 10 * blade_period;
idx_zoom       = t >= t_zoom_start_e & t <= trajectory_time;

for k = 1:n_total
    plot(t(idx_zoom), fd_blades(k, idx_zoom), '-', ...
         'Color', colors(k,:), 'LineWidth', 1.5);
end
%yline(0, 'k--', 'LineWidth', 1);

xlabel('Time (s)', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('Doppler Frequency (Hz)', 'FontSize', 14, 'FontWeight', 'bold');
title('Zoomed at END — 4 Props x 2 Blades', ...
      'FontSize', 13, 'FontWeight', 'bold');
legend(legend_str, 'Location', 'eastoutside', 'FontSize', 9);

%% ================= SUMMARY =================
fprintf('══════════════════════════════════════════════════════════════════\n');
fprintf('  SUMMARY  —  4 PROPELLERS x 2 BLADES\n');
fprintf('══════════════════════════════════════════════════════════════════\n');
fprintf('  Theoretical max blade f_d : ±%.2f Hz\n', 2*v_tip/lambda);
fprintf('  Blade rotation frequency  : %.2f Hz  (T = %.4f s)\n', ...
    prop_rpm/60, blade_period);
fprintf('  Observed peak |f_d|       : %.2f Hz\n', max(abs(fd_blades(:))));
fprintf('  Per-blade peak |f_d|:\n');
for k = 1:n_total
    fprintf('     %s   :  %.2f Hz\n', legend_str{k}, max(abs(fd_blades(k,:))));
end
fprintf('══════════════════════════════════════════════════════════════════\n');