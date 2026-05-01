clear; clc; close all;

%% ═══════════════════════════════════════════════════════════
% RADAR & TARGET PARAMETERS
%% ═══════════════════════════════════════════════════════════

hr          = 150;
zt_start    = 250;
sigma       = 10;

Pt    = 25e3;
f     = 9e9;
c     = 3e8;
lambda = c / f;
k0    = 2*pi / lambda;

Gdash = 1000;
D_az  = 4.0;
D_el  = 0.3;
Da    = D_az / lambda;
De    = D_el / lambda;

Gamma = -0.7;

tau  = 120e-9;
B    = 1 / tau;
kB   = 1.38e-23;
T    = 290;
Pn   = kB * T * B;
Pn_dB = 10*log10(Pn);

fprintf('Noise floor: %.2f dBW\n', Pn_dB);
fprintf('Lambda: %.6f m\n', lambda);
fprintf('k0: %.4f rad/m\n', k0);

%% ═══════════════════════════════════════════════════════════
% COMPLEX PATH USING WAYPOINTS
%% ═══════════════════════════════════════════════════════════

waypoints_x = [1000, 800, 400, 0, -300, -600, -400, -200, -500, -800, -3000];
waypoints_y = [1000, 1400, 1600, 1200, 800, 500, 200, -200, -600, -800, -2000];


target_speed   = 40;
num_waypoints  = length(waypoints_x);
t_param_wp     = linspace(0, 1, num_waypoints);
N_path         = 5000;
t_param_fine   = linspace(0, 1, N_path);

path_x = spline(t_param_wp, waypoints_x, t_param_fine);
path_y = spline(t_param_wp, waypoints_y, t_param_fine);

dx_path = diff(path_x);
dy_path = diff(path_y);
ds_path = sqrt(dx_path.^2 + dy_path.^2);
s_cumulative    = [0, cumsum(ds_path)];
total_path_length = s_cumulative(end);
trajectory_time   = total_path_length / target_speed;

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
    tangent_len = sqrt(dx_ds^2 + dy_ds^2);
    vx_path(i)  = target_speed * dx_ds / tangent_len;
    vy_path(i)  = target_speed * dy_ds / tangent_len;
end

fprintf('\n--- PATH SUMMARY ---\n');
fprintf('Start: (%.0f, %.0f) m\n', path_x(1), path_y(1));
fprintf('End: (%.0f, %.0f) m\n', path_x(end), path_y(end));
fprintf('Total path length: %.1f m\n', total_path_length);
fprintf('Target speed: %.1f m/s\n', target_speed);
fprintf('Total flight time: %.2f s\n', trajectory_time);

%% ═══════════════════════════════════════════════════════════
% RADAR ROTATION
%% ═══════════════════════════════════════════════════════════

rotation_rpm    = 20;
rotation_period = 60 / rotation_rpm;
rotation_rate   = 360 / rotation_period;

fprintf('\n--- RADAR ROTATION ---\n');
fprintf('RPM: %d | Period: %.2f s | Rate: %.1f deg/s\n', ...
    rotation_rpm, rotation_period, rotation_rate);

%% ═══════════════════════════════════════════════════════════
% PPI GRID
%% ═══════════════════════════════════════════════════════════

Rmax = 4500;
Nr   = 400;
Nth  = 1440;

R_vec  = linspace(0, Rmax, Nr);
RA_vec = linspace(0, 360, Nth);

[RA_grid, R_grid] = meshgrid(RA_vec, R_vec);
RA_rad = deg2rad(RA_grid);
X_grid = R_grid .* sin(RA_rad);
Y_grid = R_grid .* cos(RA_rad);

Pr_display_dB = Pn_dB * ones(Nr, Nth);

%% ═══════════════════════════════════════════════════════════
% TIME-STEP SIMULATION (PPI update)
%% ═══════════════════════════════════════════════════════════

num_rotations  = ceil(trajectory_time / rotation_period);
total_sim_time = num_rotations * rotation_period;

angle_resolution = 360 / Nth;
dt       = (angle_resolution / rotation_rate) / 2;
time_vec = 0 : dt : total_sim_time;
num_steps = length(time_vec);

detect_log = [];

for step = 1:num_steps

    t_current         = time_vec(step);
    distance_traveled = target_speed * t_current;

    if distance_traveled >= total_path_length
        xt     = path_x(end);  yt     = path_y(end);
        vx_now = vx_path(end); vy_now = vy_path(end);
        in_flight = false;
    else
        idx  = find(s_cumulative <= distance_traveled, 1, 'last');
        idx  = min(idx, N_path - 1);
        frac = (distance_traveled - s_cumulative(idx)) / ...
               (s_cumulative(idx+1) - s_cumulative(idx) + eps);
        frac   = min(max(frac,0),1);
        xt     = path_x(idx)  + frac*(path_x(idx+1)  - path_x(idx));
        yt     = path_y(idx)  + frac*(path_y(idx+1)  - path_y(idx));
        vx_now = vx_path(idx) + frac*(vx_path(idx+1) - vx_path(idx));
        vy_now = vy_path(idx) + frac*(vy_path(idx+1) - vy_path(idx));
        v_mag  = sqrt(vx_now^2 + vy_now^2);
        vx_now = target_speed * vx_now / v_mag;
        vy_now = target_speed * vy_now / v_mag;
        in_flight = true;
    end

    zt       = zt_start;
    R_planar = sqrt(xt^2 + yt^2);
    if R_planar < 10, continue; end

    R_slant   = sqrt(xt^2 + yt^2 + (zt-hr)^2);
    elevation = atand((zt-hr)/R_planar);
    los_x = xt/R_planar; los_y = yt/R_planar;

    cos_theta_val = (vx_now*los_x + vy_now*los_y)/target_speed;
    cos_theta_val = max(-1,min(1,cos_theta_val));
    v_radial  = target_speed * cos_theta_val;
    f_doppler = -(2/lambda) * v_radial;

    antenna_angle = mod(rotation_rate * t_current, 360);
    theta_target  = atan2d(xt,yt);
    if theta_target < 0, theta_target = theta_target + 360; end
    delta_az = mod(antenna_angle - theta_target + 180, 360) - 180;
    if abs(delta_az) > 90, continue; end

    u_az = pi*Da*sind(delta_az);
    if abs(u_az)<1e-9, g_az=1.0; else, g_az=(sin(u_az)/u_az)^2; end
    if g_az < 1e-12, continue; end

    u_el = pi*De*sind(elevation);
    if abs(u_el)<1e-9, g_el=1.0; else, g_el=(sin(u_el)/u_el)^2; end

    G_prime = Gdash * g_az * g_el;

    dd = sqrt(R_planar^2+(zt-hr)^2); di = sqrt(R_planar^2+(zt+hr)^2);
    Ed = (1/dd)*exp(-1j*k0*dd);
    Ei = Gamma*(1/di)*exp(-1j*k0*di);
    F_amp = abs(Ed+Ei)/abs(Ed); Fpow4 = F_amp^4;

    Pr    = (Pt*G_prime^2*lambda^2*sigma*Fpow4)/((4*pi)^3*R_slant^4);
    Pr_dB = max(10*log10(Pr+eps), Pn_dB);

    [~,idx_angle] = min(abs(RA_vec-antenna_angle));
    [~,idx_range] = min(abs(R_vec-R_planar));
    range_width = 3;
    r_indices = max(1,idx_range-range_width):min(Nr,idx_range+range_width);
    Pr_display_dB(r_indices,idx_angle) = ...
        max(Pr_display_dB(r_indices,idx_angle), Pr_dB);

    if in_flight && Pr_dB > Pn_dB+3
        detect_log(end+1,:) = [t_current,xt,yt,R_slant, ...
            cos_theta_val,v_radial,f_doppler,Pr_dB,vx_now,vy_now];
    end
end

fprintf('\nPPI simulation complete!\n');

%% ═══════════════════════════════════════════════════════════
% FIGURE 1 — PPI RADAR DISPLAY
%% ═══════════════════════════════════════════════════════════

figure('Color','k','Position',[50 50 1200 950]);
surf(X_grid/1000,Y_grid/1000,zeros(size(X_grid)),Pr_display_dB, ...
    'EdgeColor','none','FaceColor','interp');
view(2); hold on; axis equal;
colormap(jet(256)); caxis([Pn_dB-3, max(Pr_display_dB(:))]);
cb=colorbar; ylabel(cb,'Received Power (dBW)','Color','w','FontSize',12,'FontWeight','bold');
set(cb,'Color','w');
xlabel('X (km) → East','Color','w','FontSize',14,'FontWeight','bold');
ylabel('Y (km) → North','Color','w','FontSize',14,'FontWeight','bold');
set(gca,'Color','k','XColor','w','YColor','w','FontSize',12);
grid on; set(gca,'GridColor','w','GridAlpha',0.3);
plot3([-Rmax Rmax]/1000,[0 0],[1 1],'w-','LineWidth',1.5);
plot3([0 0],[-Rmax Rmax]/1000,[1 1],'w-','LineWidth',1.5);
plot3(0,0,2,'wo','MarkerSize',16,'MarkerFaceColor','w','LineWidth',2);
text(0.12,-0.15,2,'RADAR','Color','w','FontSize',11,'FontWeight','bold');
lbl=Rmax*1.1/1000;
text( 0, lbl,1,'N','Color','w','FontSize',18,'FontWeight','bold','HorizontalAlignment','center');
text(lbl, 0, 1,'E','Color','w','FontSize',18,'FontWeight','bold','HorizontalAlignment','center');
text( 0,-lbl,1,'S','Color','w','FontSize',18,'FontWeight','bold','HorizontalAlignment','center');
text(-lbl,0, 1,'W','Color','w','FontSize',18,'FontWeight','bold','HorizontalAlignment','center');
title(sprintf('Complex Path Target | v=%.0f m/s | %d RPM', ...
    target_speed,rotation_rpm),'Color','w','FontSize',13,'FontWeight','bold');
xlim([-Rmax Rmax]/1000); ylim([-Rmax Rmax]/1000);

%% ═══════════════════════════════════════════════════════════
% COMPUTE Doppler + Pr ON FULL TIME AXIS
%% ═══════════════════════════════════════════════════════════

sigma_body = 10;
dt_plot    = trajectory_time / (N_path - 1);
t_full     = 0 : dt_plot : total_sim_time;
N_full     = length(t_full);

fd_full    = zeros(1, N_full);
Pr_full_dB = zeros(1, N_full);
Pr_full_W  = zeros(1, N_full);

fprintf('\nCalculating Doppler + Power on full time axis...\n');

for i = 1:N_full

    t_i               = t_full(i);
    distance_traveled = target_speed * t_i;

    if distance_traveled >= total_path_length
        xt_i=path_x(end); yt_i=path_y(end);
        vx_i=vx_path(end); vy_i=vy_path(end);
    else
        idx_p  = find(s_cumulative <= distance_traveled, 1,'last');
        idx_p  = min(idx_p, N_path-1);
        frac_p = (distance_traveled - s_cumulative(idx_p)) / ...
                 (s_cumulative(idx_p+1) - s_cumulative(idx_p) + eps);
        frac_p = min(max(frac_p,0),1);
        xt_i = path_x(idx_p)  + frac_p*(path_x(idx_p+1)  - path_x(idx_p));
        yt_i = path_y(idx_p)  + frac_p*(path_y(idx_p+1)  - path_y(idx_p));
        vx_i = vx_path(idx_p) + frac_p*(vx_path(idx_p+1) - vx_path(idx_p));
        vy_i = vy_path(idx_p) + frac_p*(vy_path(idx_p+1) - vy_path(idx_p));
    end

    v_mag_i = sqrt(vx_i^2+vy_i^2);
    if v_mag_i>0, vx_i=target_speed*vx_i/v_mag_i; vy_i=target_speed*vy_i/v_mag_i; end

    R_planar_i = sqrt(xt_i^2+yt_i^2);
    if R_planar_i < 10
        fd_full(i)=0; Pr_full_dB(i)=Pn_dB; Pr_full_W(i)=10^(Pn_dB/10); continue;
    end

    dz        = zt_start - hr;
    R_slant_i = sqrt(R_planar_i^2+dz^2);
    elev_i    = atand(dz/R_planar_i);
    los_x_i   = xt_i/R_planar_i; los_y_i = yt_i/R_planar_i;

    v_dot_los   = vx_i*los_x_i + vy_i*los_y_i;
    cos_theta_i = max(-1,min(1,v_dot_los/target_speed));
    fd_full(i)  = -(2/lambda) * target_speed * cos_theta_i;

    u_el_i = pi*De*sind(elev_i);
    if abs(u_el_i)<1e-9, g_el_i=1.0; else, g_el_i=(sin(u_el_i)/u_el_i)^2; end
    G_prime_i = Gdash * 1.0 * g_el_i;

    dd_i = sqrt(R_planar_i^2+(zt_start-hr)^2);
    di_i = sqrt(R_planar_i^2+(zt_start+hr)^2);
    Ed_i = (1/dd_i)*exp(-1j*k0*dd_i);
    Ei_i = Gamma*(1/di_i)*exp(-1j*k0*di_i);
    F_amp_i = abs(Ed_i+Ei_i)/abs(Ed_i); Fpow4_i = F_amp_i^4;

    Pr_i          = (Pt*G_prime_i^2*lambda^2*sigma_body*Fpow4_i)/((4*pi)^3*R_slant_i^4);
    Pr_full_W(i)  = max(Pr_i, 10^(Pn_dB/10));
    Pr_full_dB(i) = max(10*log10(Pr_i+eps), Pn_dB);
end

fprintf('Done!\n\n');

Pr_display_min = Pn_dB;
Pr_display_max = max(Pr_full_dB);

%% ═══════════════════════════════════════════════════════════
% DOPPLER BIN PARAMETERS
%% ═══════════════════════════════════════════════════════════

N_bins       = 200;
fd_max_bin   = 6000;
fd_min_bin   = -6000;
N_time_slots = 300;

bin_width    = (fd_max_bin - fd_min_bin) / N_bins;
bin_edges    = linspace(fd_min_bin, fd_max_bin, N_bins+1);
bin_centers  = (bin_edges(1:end-1) + bin_edges(2:end)) / 2;
t_edges_plot = linspace(0, total_sim_time, N_time_slots+1);
t_centers_plot = (t_edges_plot(1:end-1) + t_edges_plot(2:end)) / 2;
dt_slot      = total_sim_time / N_time_slots;

fprintf('══════════════════════════════════════════════\n');
fprintf(' DOPPLER BIN PARAMETERS\n');
fprintf('══════════════════════════════════════════════\n');
fprintf(' Total bins   : %d\n', N_bins);
fprintf(' Bin width    : %.2f Hz\n', bin_width);
fprintf(' Freq range   : %.0f to %.0f Hz\n', fd_min_bin, fd_max_bin);
fprintf(' Time slots   : %d (%.3f s each)\n', N_time_slots, dt_slot);
fprintf('══════════════════════════════════════════════\n\n');

%% ═══════════════════════════════════════════════════════════
% ACCUMULATE POWER INTO (TIME SLOT × DOPPLER BIN) CELLS
%% ═══════════════════════════════════════════════════════════

bin_Pr_W  = zeros(N_time_slots, N_bins);
bin_count = zeros(N_time_slots, N_bins);

for i = 1:N_full
    if fd_full(i) < fd_min_bin || fd_full(i) > fd_max_bin, continue; end
    b  = floor((fd_full(i)-fd_min_bin)/bin_width)+1;
    b  = max(1,min(N_bins,b));
    ts = floor(t_full(i)/dt_slot)+1;
    ts = max(1,min(N_time_slots,ts));
    bin_Pr_W(ts,b)  = bin_Pr_W(ts,b)  + Pr_full_W(i);
    bin_count(ts,b)  = bin_count(ts,b) + 1;
end

bin_Pr_dB = Pn_dB * ones(N_time_slots, N_bins);
occupied  = bin_count > 0;
bin_Pr_dB(occupied) = 10*log10(bin_Pr_W(occupied));
bin_Pr_dB = max(bin_Pr_dB, Pn_dB);

bin_Pr_min = Pn_dB;
bin_Pr_max = max(bin_Pr_dB(:));

fprintf('Binning complete!\n');
fprintf(' Occupied cells : %d / %d\n\n', sum(occupied(:)), N_time_slots*N_bins);

%% ═══════════════════════════════════════════════════════════
% FIGURE 2 — CONTINUOUS Doppler vs Time
%       *** BACKGROUND = NOISE FLOOR COLOUR ***
%% ═══════════════════════════════════════════════════════════

fig2 = figure('Color','w','Position',[100 60 1400 620]);
ax2  = axes('Parent',fig2);
hold(ax2,'on');

cmap = jet(256);

% ── Noise-floor colour from jet ──────────────────────────
noise_color_fig2 = cmap(1,:);          % maps to Pr_display_min
set(ax2, 'Color', noise_color_fig2);   % axes background = noise floor

for seg = 1:N_full-1
    C_avg  = (Pr_full_dB(seg)+Pr_full_dB(seg+1))/2;
    c_norm = (C_avg - Pr_display_min)/(Pr_display_max - Pr_display_min + eps);
    c_norm = max(0,min(1,c_norm));
    c_idx  = max(1,min(256,round(c_norm*255)+1));
    plot(ax2,[t_full(seg),t_full(seg+1)],[fd_full(seg),fd_full(seg+1)], ...
        '-','Color',cmap(c_idx,:),'LineWidth',2);
end

h_sc = scatter(ax2,t_full,fd_full,1,Pr_full_dB,'filled');
h_sc.Visible = 'off';
colormap(ax2,jet(256));
cb2 = colorbar(ax2);
caxis(ax2,[Pr_display_min, Pr_display_max]);
ylabel(cb2,'Received Power P_r (dBW)','FontSize',11,'FontWeight','bold');

yline(ax2,0,'w--','LineWidth',1.5);       % white so it's visible on dark bg
xline(ax2,trajectory_time,'w--','LineWidth',1.5);

text(ax2,total_sim_time*0.01, fd_max_bin*1.06, ...
    sprintf('Noise Floor = %.1f dBW',Pn_dB), ...
    'FontSize',10,'Color','w','FontWeight','bold');

xlabel(ax2,'Time (s)','FontSize',13,'FontWeight','bold');
ylabel(ax2,'Doppler Frequency f_d (Hz)','FontSize',13,'FontWeight','bold');
title(ax2,{'Doppler Frequency vs Time (Body)', ...
    sprintf('v=%.0f m/s | \\sigma=%.0f m^2 | Colour = P_r (dBW)', ...
    target_speed,sigma_body)},'FontSize',12,'FontWeight','bold');
xlim(ax2,[0, total_sim_time]);
ylim(ax2,[fd_min_bin*1.15, fd_max_bin*1.15]);
grid(ax2,'on');
set(ax2,'GridColor','w','GridAlpha',0.25);   % subtle white grid on dark bg
box(ax2,'on');
set(ax2,'XColor','k','YColor','k','FontSize',11);
hold(ax2,'off');

%% ═══════════════════════════════════════════════════════════
% FIGURE 3 — BINNED Doppler vs Time
%% ═══════════════════════════════════════════════════════════

fig3 = figure('Color','w','Position',[120 80 1400 700]);
ax3  = axes('Parent',fig3);
hold(ax3,'on');

cmap_bin = jet(256);

% ── Noise-floor colour (index 1 of jet) ─────────────────
noise_color_fig3 = cmap_bin(1,:);

% ── Paint the ENTIRE plot area as one big noise-floor rectangle ──
%    (much faster than looping over every empty cell)
fill(ax3, ...
     [0 total_sim_time total_sim_time 0 0], ...
     [fd_min_bin fd_min_bin fd_max_bin fd_max_bin fd_min_bin], ...
     noise_color_fig3, 'EdgeColor','none');

% ── Now paint ONLY occupied cells on top ─────────────────
for ts = 1:N_time_slots
    for b = 1:N_bins
        if bin_count(ts,b) == 0
            continue;                       % already noise-floor colour
        end
        t_L = t_edges_plot(ts);
        t_R = t_edges_plot(ts+1);
        f_B = bin_edges(b);
        f_T = bin_edges(b+1);

        C_val  = bin_Pr_dB(ts,b);
        c_norm = (C_val - bin_Pr_min)/(bin_Pr_max - bin_Pr_min + eps);
        c_norm = max(0, min(1, c_norm));
        c_idx  = max(1, min(256, round(c_norm*255)+1));
        col    = cmap_bin(c_idx,:);

        fill(ax3, ...
             [t_L t_R t_R t_L t_L], ...
             [f_B f_B f_T f_T f_B], ...
             col, 'EdgeColor','none');
    end
end



% Zero Doppler reference — white dashed (visible on dark bg)
yline(ax3, 0, 'w--', 'LineWidth', 2.0);

% End of flight marker
xline(ax3, trajectory_time, 'w--', 'LineWidth', 1.8);
text(ax3, trajectory_time + total_sim_time*0.005, fd_max_bin*0.82, ...
    sprintf('End of\nflight\nt=%.1fs', trajectory_time), ...
    'Color','w','FontSize',9,'FontWeight','bold');

% Colorbar
scatter(ax3, t_centers_plot(1),  bin_centers(1),  1, bin_Pr_min, 'filled','Visible','off');
scatter(ax3, t_centers_plot(end),bin_centers(end), 1, bin_Pr_max, 'filled','Visible','off');
colormap(ax3, jet(256));
cb3 = colorbar(ax3);
caxis(ax3, [bin_Pr_min, bin_Pr_max]);
ylabel(cb3,'Summed Received Power P_r (dBW)','FontSize',11,'FontWeight','bold');

% Axis labels & appearance
xlabel(ax3,'Time (s)','FontSize',13,'FontWeight','bold');
ylabel(ax3,'Doppler Frequency f_d (Hz)','FontSize',13,'FontWeight','bold');
set(ax3,'Color', noise_color_fig3, ...     % axes bg matches noise floor
    'XColor','k','YColor','k','FontSize',11);

key_ticks = fd_min_bin : 1200 : fd_max_bin;
yticks(ax3, key_ticks);

title(ax3, { ...
    sprintf('Time–Doppler Received Power Map | BINNED (%d bins × %d time slots)', ...
        N_bins, N_time_slots), ...
    sprintf(['v=%.0f m/s | \\sigma=%.0f m^2 | Bin width=%.1f Hz | ' ...
             'Background = Noise Floor | Colour = P_r'], ...
        target_speed, sigma_body, bin_width)}, ...
    'FontSize',12,'FontWeight','bold');

% title(ax3,'Time–Doppler Received Power Map','FontSize',12,'FontWeight','bold');

xlim(ax3,[0, total_sim_time]);
ylim(ax3,[fd_min_bin, fd_max_bin]);
box(ax3,'on');
hold(ax3,'off');

%% ═══════════════════════════════════════════════════════════
% CONSOLE — BIN SUMMARY
%% ═══════════════════════════════════════════════════════════

fprintf('══════════════════════════════════════════════════════════════\n');
fprintf(' DOPPLER BIN SUMMARY (every 20th bin)\n');
fprintf('══════════════════════════════════════════════════════════════\n');
fprintf('%-6s | %-20s | %-8s | %-12s\n','Bin','Freq range (Hz)','Count','Pr_sum(dBW)');
fprintf('%s\n',repmat('-',1,54));

for b = 1:20:N_bins
    tc = sum(bin_count(:,b));
    if tc==0
        fprintf('%-6d | %+6.0f to %+6.0f | %-8d | %s\n', ...
            b, bin_edges(b), bin_edges(b+1), 0, '---');
    else
        tp  = sum(bin_Pr_W(:,b));
        tdb = 10*log10(tp+eps);
        fprintf('%-6d | %+6.0f to %+6.0f | %-8d | %-12.2f\n', ...
            b, bin_edges(b), bin_edges(b+1), tc, tdb);
    end
end
fprintf('%s\n\n',repmat('-',1,54));
fprintf('Total points     : %d\n', N_full);
fprintf('Points in range  : %d\n', sum(bin_count(:)));
fprintf('Noise floor      : %.2f dBW\n', Pn_dB);
fprintf('Max binned power : %.2f dBW\n', bin_Pr_max);
fprintf('══════════════════════════════════════════════════════════════\n');

%% ═══════════════════════════════════════════════════════════
% DETECTION SUMMARY
%% ═══════════════════════════════════════════════════════════

if ~isempty(detect_log)
    fprintf('\nRADAR DETECTED THE TARGET!\n');
    fprintf('Total detections: %d\n\n',size(detect_log,1));
    fprintf(' Range: %.1f to %.1f m\n',min(detect_log(:,4)),max(detect_log(:,4)));
    fprintf(' Max Doppler: %.1f Hz\n',max(detect_log(:,7)));
    fprintf(' Min Doppler: %.1f Hz\n',min(detect_log(:,7)));
    fprintf(' Max received power: %.2f dBW\n',max(detect_log(:,8)));
    fprintf(' Peak SNR: %.2f dB\n', max(detect_log(:,8))-Pn_dB);
else
    fprintf('\nNo detections logged.\n');
end