%% ═══════════════════════════════════════════════════════════════════════════
%  COMBINED DRONE RADAR SIMULATION — BODY + PROPELLERS (CST RCS)

clear; clc; close all;

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 1 — LOAD CST DATA: DRONE BODY
%  ───────────────────────────────────────────────────────────────────────────
fprintf('══════════════════════════════════════════════════════════════\n');
fprintf('  LOADING CST DATA\n');
fprintf('══════════════════════════════════════════════════════════════\n');

body_file = 'drone_results_dbm2.txt';
if ~isfile(body_file)
    error('Body CST file "%s" not found in:\n  %s', body_file, pwd);
end

opts = detectImportOptions(body_file, 'FileType','text');
opts.DataLines              = [3, Inf];
opts.VariableNamesLine      = 0;
opts.Delimiter              = {' ','\t'};
opts.ConsecutiveDelimitersRule = 'join';
opts.ExtraColumnsRule       = 'ignore';
raw_body = readmatrix(body_file, opts);

theta_body_raw = raw_body(:,1);
phi_body_raw   = raw_body(:,2);
rcs_body_m2    = 10.^(raw_body(:,3) / 10);

rcs_body_interp = scatteredInterpolant(theta_body_raw, phi_body_raw, rcs_body_m2, ...
                                        'linear','nearest');

fprintf('  BODY   | File: %s | Points: %d | RCS: %.2f to %.2f dBsm\n', ...
        body_file, length(theta_body_raw), ...
        min(raw_body(:,3)), max(raw_body(:,3)));

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 2 — LOAD CST DATA: PROPELLER
%  ───────────────────────────────────────────────────────────────────────────
prop_file = 'propeller_db_m2.txt';
if ~isfile(prop_file)
    error('Propeller CST file "%s" not found in:\n  %s', prop_file, pwd);
end

fid = fopen(prop_file,'r');
fgetl(fid);  fgetl(fid);   % skip two header lines
raw_prop = [];
while ~feof(fid)
    line = fgetl(fid);
    if ischar(line) && ~isempty(strtrim(line))
        vals = sscanf(strtrim(line),'%f');
        if length(vals) >= 3,  raw_prop(end+1,:) = vals(1:3);  end  %#ok<AGROW>
    end
end
fclose(fid);

theta_prop_raw = raw_prop(:,1);
phi_prop_raw   = raw_prop(:,2);
rcs_prop_m2    = 10.^(raw_prop(:,3) / 10);

rcs_prop_interp = scatteredInterpolant(theta_prop_raw, phi_prop_raw, rcs_prop_m2, ...
                                        'linear','nearest');

fprintf('  PROP   | File: %s | Points: %d | RCS: %.2f to %.2f dBsm\n\n', ...
        prop_file, length(theta_prop_raw), ...
        min(raw_prop(:,3)), max(raw_prop(:,3)));

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 3 — RADAR SYSTEM PARAMETERS
%  ───────────────────────────────────────────────────────────────────────────
fprintf('══════════════════════════════════════════════════════════════\n');
fprintf('  RADAR PARAMETERS\n');
fprintf('══════════════════════════════════════════════════════════════\n');

hr       = 150;      % [m]   radar height
zt_start = 250;      % [m]   drone altitude (constant)

Pt       = 25e3;     % [W]   peak transmit power
f        = 9e9;      % [Hz]  X-band carrier
c        = 3e8;
lambda   = c / f;    % [m]   wavelength
k0       = 2*pi / lambda;

Gdash    = 1000;     % [-]   peak gain (linear)
D_az     = 4.0;      % [m]   azimuth aperture
D_el     = 0.3;      % [m]   elevation aperture
Da       = D_az / lambda;
De       = D_el / lambda;

Gamma    = -0.7;     % [-]   two-ray reflection coefficient

tau      = 120e-9;
B        = 1/tau;
kB       = 1.38e-23;
T_sys    = 290;
Pn       = kB*T_sys*B;
Pn_dB    = 10*log10(Pn);
Pn_W     = Pn;

fprintf('  f = %.0f GHz | lambda = %.4f m | k0 = %.2f rad/m\n', f/1e9, lambda, k0);
fprintf('  Pt = %.0f kW | G = %.0f (lin) | Noise = %.2f dBW\n\n', Pt/1e3, Gdash, Pn_dB);

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 4 — DRONE PHYSICAL PARAMETERS
%  ───────────────────────────────────────────────────────────────────────────
drone_mass    = 1.0;
g_accel       = 9.81;
Cd            = 0.8;
A_frontal     = (15.309/100)*(3.0/100) + 4*0.08*0.01 + 4*0.02*0.02;
Cd_A          = Cd * A_frontal;
rho_air       = 1.225;
max_pitch_rad = deg2rad(50);
max_roll_rad  = deg2rad(60);

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 5 — PROPELLER PARAMETERS
%  ───────────────────────────────────────────────────────────────────────────
propeller_rpm  = 4000;
Omega          = propeller_rpm * 2*pi/60;   % [rad/s]  TRUE angular rate
blade_length   = 0.08;                       % [m]  = 80 mm radius
prop_offset_z  = 0.05;                       % [m]
arm_length     = 0.16;                       % [m]

arm_angles_deg = [45, 135, 225, 315];
spin_dir       = [+1, -1,  +1,  -1];
phi0_props     = [0, pi/4, pi/2, 3*pi/4];

fd_blade_amp   = (2/lambda)*Omega*blade_length;   % [Hz] theoretical peak

fprintf('══════════════════════════════════════════════════════════════\n');
fprintf('  PROPELLER PARAMETERS\n');
fprintf('══════════════════════════════════════════════════════════════\n');
fprintf('  RPM=%d | Omega=%.1f rad/s | Blade=%.0fmm | fd_peak=±%.1fHz\n\n', ...
        propeller_rpm, Omega, blade_length*1000, fd_blade_amp);

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 6 — FLIGHT PATH
%  ───────────────────────────────────────────────────────────────────────────
target_speed = 60;

waypoints_x = [2200, -2400];
waypoints_y = [2200, 2200];

N_path   = 5000;
t_wp     = linspace(0,1,length(waypoints_x));
t_fine   = linspace(0,1,N_path);

path_x = spline(t_wp, waypoints_x, t_fine);
path_y = spline(t_wp, waypoints_y, t_fine);

ds_path      = sqrt(diff(path_x).^2 + diff(path_y).^2);
s_cumulative = [0, cumsum(ds_path)];
total_path_length = s_cumulative(end);
flight_time       = total_path_length / target_speed;

vx_path = zeros(1,N_path);
vy_path = zeros(1,N_path);
for i = 1:N_path
    if     i == 1,      dx=path_x(2)-path_x(1);       dy=path_y(2)-path_y(1);
    elseif i == N_path, dx=path_x(end)-path_x(end-1); dy=path_y(end)-path_y(end-1);
    else,               dx=path_x(i+1)-path_x(i-1);   dy=path_y(i+1)-path_y(i-1);
    end
    tl=sqrt(dx^2+dy^2)+eps;
    vx_path(i)=target_speed*dx/tl;  vy_path(i)=target_speed*dy/tl;
end

fprintf('══════════════════════════════════════════════════════════════\n');
fprintf('  FLIGHT PATH\n');
fprintf('══════════════════════════════════════════════════════════════\n');
fprintf('  Start: (%.0f,%.0f) m | End: (%.0f,%.0f) m\n', ...
        path_x(1),path_y(1),path_x(end),path_y(end));
fprintf('  Length: %.1f m | Speed: %.0f m/s | Time: %.2f s\n\n', ...
        total_path_length, target_speed, flight_time);

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 7 — ATTITUDE ANGLES ALONG PATH
%  ───────────────────────────────────────────────────────────────────────────
ax_path = zeros(1,N_path);
ay_path = zeros(1,N_path);
for i = 2:N_path-1
    dt_l = ds_path(i)/(target_speed+eps);
    ax_path(i) = (vx_path(i+1)-vx_path(i-1))/(2*dt_l);
    ay_path(i) = (vy_path(i+1)-vy_path(i-1))/(2*dt_l);
end
ax_path(1)=ax_path(2);  ax_path(end)=ax_path(end-1);
ay_path(1)=ay_path(2);  ay_path(end)=ay_path(end-1);

pitch_path = zeros(1,N_path);
roll_path  = zeros(1,N_path);
for i = 1:N_path
    spd=sqrt(vx_path(i)^2+vy_path(i)^2);
    if spd<0.1, continue; end
    ux=vx_path(i)/spd;  uy=vy_path(i)/spd;
    Fd=0.5*rho_air*spd^2*Cd_A;
    pitch_path(i) = max(-atan2(Fd,drone_mass*g_accel), -max_pitch_rad);
    a_lat = -ax_path(i)*uy + ay_path(i)*ux;
    roll_path(i)  = max(-max_roll_rad, min(max_roll_rad, atan2(a_lat,g_accel)));
end
roll_path = movmean(roll_path,15);
roll_path = max(-max_roll_rad, min(max_roll_rad, roll_path));

fprintf('  Pitch: %.1f° to %.1f° | Roll: %.1f° to %.1f°\n\n', ...
        rad2deg(min(pitch_path)), rad2deg(max(pitch_path)), ...
        rad2deg(min(roll_path)),  rad2deg(max(roll_path)));

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 8 — MAIN SIMULATION LOOP

N_vis_cycles = 35;
Omega_vis    = N_vis_cycles*2*pi / flight_time;
N_plot       = min(N_vis_cycles*80, 10000);
t_plot       = linspace(0, flight_time, N_plot);

fprintf('══════════════════════════════════════════════════════════════\n');
fprintf('  RUNNING COMBINED SIMULATION  (%d time steps)\n', N_plot);
fprintf('══════════════════════════════════════════════════════════════\n');

% Pre-allocate
fd_body    = zeros(1, N_plot);         % body Doppler [Hz]
Pr_body_W  = zeros(1, N_plot);         % body received power [W]
sigma_body_log = zeros(1, N_plot);     % body CST RCS [m²]

fd_blade    = zeros(4, 2, N_plot);     % blade Doppler [Hz]
Pr_blade_W  = zeros(4, 2, N_plot);     % blade received power [W]

xt_log   = zeros(1,N_plot);
yt_log   = zeros(1,N_plot);
Rpl_log  = zeros(1,N_plot);
valid    = false(1,N_plot);

for i = 1:N_plot

    ti   = t_plot(i);
    dist = target_speed*ti;

    %% — Interpolate drone state from path ——————————————————————————————————
    if dist >= total_path_length
        xi=path_x(end);  yi=path_y(end);
        vxi=vx_path(end); vyi=vy_path(end);
        pit=pitch_path(end);  rol=roll_path(end);
    else
        idx=find(s_cumulative<=dist,1,'last');
        idx=min(idx,N_path-1);
        fr=min(max((dist-s_cumulative(idx))/(s_cumulative(idx+1)-s_cumulative(idx)+eps),0),1);
        xi  = path_x(idx)  + fr*(path_x(min(idx+1,N_path))  - path_x(idx));
        yi  = path_y(idx)  + fr*(path_y(min(idx+1,N_path))  - path_y(idx));
        vxi = vx_path(idx) + fr*(vx_path(min(idx+1,N_path)) - vx_path(idx));
        vyi = vy_path(idx) + fr*(vy_path(min(idx+1,N_path)) - vy_path(idx));
        pit = pitch_path(idx)+fr*(pitch_path(min(idx+1,N_path))-pitch_path(idx));
        rol = roll_path(idx) +fr*(roll_path(min(idx+1,N_path)) -roll_path(idx));
    end
    vm=sqrt(vxi^2+vyi^2);
    if vm>0, vxi=target_speed*vxi/vm; vyi=target_speed*vyi/vm; end

    Rpl=sqrt(xi^2+yi^2);
    xt_log(i)=xi;  yt_log(i)=yi;  Rpl_log(i)=Rpl;
    if Rpl<10, continue; end

    %% — Common geometry ————————————————————————————————————————————————————
    dz      = zt_start - hr;
    R_sl    = sqrt(Rpl^2 + dz^2);               % slant range to drone
    elev    = atand(dz/Rpl);                     % elevation angle [°]
    lx      = -xi/Rpl;  ly = -yi/Rpl;           % horiz LOS unit (drone→radar)

    % Antenna elevation gain
    ue   = pi*De*sind(elev);
    g_el = (abs(ue)<1e-9)+(abs(ue)>=1e-9)*(sin(ue)/ue)^2;
    G_el = Gdash*g_el;

    % Two-ray propagation factor
    dd  = sqrt(Rpl^2+(zt_start-hr)^2);
    di  = sqrt(Rpl^2+(zt_start+hr)^2);
    Ed  = (1/dd)*exp(-1j*k0*dd);
    Ei  = Gamma*(1/di)*exp(-1j*k0*di);
    Fp4 = (abs(Ed+Ei))^4 * dd^4;   % normalised two-ray factor

    % Drone heading
    heading = atan2(vyi,vxi);

    valid(i) = true;

    %% ── BODY CONTRIBUTION ─────────────────────────────────────────────────
  
    fd_body(i) = -(2/lambda)*(vxi*lx + vyi*ly)*cosd(elev);

    % Body RCS: rotate world-frame LOS to body frame, look up CST
    [th_b, ph_b] = world_to_cst_angles(xi, yi, zt_start, hr, vxi, vyi, pit, rol);
    sigma_b      = max(rcs_body_interp(th_b, ph_b), 1e-12);
    sigma_body_log(i) = sigma_b;

    % Radar range equation — body
    Pr_body_W(i) = max((Pt*G_el^2*lambda^2*sigma_b*Fp4)/((4*pi)^3*R_sl^4), Pn_W);

    %% ── PROPELLER CONTRIBUTIONS ───────────────────────────────────────────
    for p = 1:4

        % Hub world-frame position
        arm_ang = deg2rad(arm_angles_deg(p)) + heading;
        hub_x   = xi + arm_length*cos(arm_ang);
        hub_y   = yi + arm_length*sin(arm_ang);
        hub_z   = zt_start + prop_offset_z;

        % Visual blade angle (display only — reduced rate)
        a1_vis = spin_dir(p)*Omega_vis*ti + phi0_props(p);

        for bl = 1:2
            ang_vis = a1_vis + (bl-1)*pi;

            % Blade tip position
            tip_x = hub_x + blade_length*cos(ang_vis);
            tip_y = hub_y + blade_length*sin(ang_vis);
            tip_z = hub_z;

            % Blade tip velocity — TRUE Omega for correct Doppler amplitude
            %   v_rot = d/dt[r·cos(Ω·t), r·sin(Ω·t)] = [−r·Ω·sin, r·Ω·cos]
            vrot_x = -blade_length*Omega*spin_dir(p)*sin(ang_vis);
            vrot_y =  blade_length*Omega*spin_dir(p)*cos(ang_vis);
            vtip_x = vxi + vrot_x;   % total tip velocity X [m/s]
            vtip_y = vyi + vrot_y;   % total tip velocity Y [m/s]

            % Blade Doppler — includes both body translation and micro-Doppler
            %   fd = −(2/λ) · v_tip · LOS_unit_3D
            %   For horizontal motion:  = −(2/λ)·(vtip_x·lx + vtip_y·ly)·cos(elev)
            fd_blade(p,bl,i) = -(2/lambda)*(vtip_x*lx + vtip_y*ly)*cosd(elev);

            % Propeller RCS — look up from blade TIP LOS in body frame
            [th_tip, ph_tip] = world_to_cst_angles( ...
                tip_x, tip_y, tip_z, hr, vxi, vyi, pit, rol);
            sigma_tip = max(rcs_prop_interp(th_tip, ph_tip), 1e-12);

            % Radar range equation — blade (uses slant range to blade TIP)
            Rtip_sl = sqrt(tip_x^2 + tip_y^2 + (tip_z-hr)^2);
            Pr_blade_W(p,bl,i) = max( ...
                (Pt*G_el^2*lambda^2*sigma_tip*Fp4)/((4*pi)^3*Rtip_sl^4), Pn_W);
        end
    end
end

fprintf('  Simulation complete.\n\n');

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 9 — INCOHERENT COMBINATION

Pr_prop_sum_W = squeeze(sum(sum(Pr_blade_W,1),2))';   % [1 × N_plot]
Pr_total_W    = Pr_body_W + Pr_prop_sum_W;             % [1 × N_plot]
Pr_total_dB   = max(10*log10(Pr_total_W), Pn_dB);

Pr_body_dB    = max(10*log10(Pr_body_W),    Pn_dB);
Pr_prop_dB    = max(10*log10(max(Pr_prop_sum_W, Pn_W)), Pn_dB);

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 10 — TIME-DOPPLER BINNING (combined)
fd_body_max  = (2/lambda)*target_speed;
fd_total_max = fd_body_max + fd_blade_amp;
fd_max_bin   = ceil(fd_total_max/500)*500 + 500;
fd_min_bin   = -fd_max_bin;

N_bins       = 200;
N_time_slots = 300;
bin_width    = (fd_max_bin-fd_min_bin)/N_bins;
bin_edges    = linspace(fd_min_bin, fd_max_bin, N_bins+1);
bin_centers  = (bin_edges(1:end-1)+bin_edges(2:end))/2;
t_edges      = linspace(0, flight_time, N_time_slots+1);
t_centers    = (t_edges(1:end-1)+t_edges(2:end))/2;
dt_slot      = flight_time/N_time_slots;

% Initialise at noise power floor
bin_W   = Pn_W * ones(N_time_slots, N_bins);
bin_ct  = zeros(N_time_slots, N_bins);

get_ts = @(t)  max(1,min(N_time_slots, floor(t/dt_slot)+1));
get_b  = @(fd) max(1,min(N_bins,       floor((fd-fd_min_bin)/bin_width)+1));

fprintf('  Binning body + 8 blades into time-Doppler map...\n');

for i = 1:N_plot
    if ~valid(i), continue; end
    ts = get_ts(t_plot(i));

    % — Body contribution into bins ——
    if fd_body(i) >= fd_min_bin && fd_body(i) <= fd_max_bin
        b = get_b(fd_body(i));
        bin_W(ts,b)  = bin_W(ts,b)  + Pr_body_W(i);
        bin_ct(ts,b) = bin_ct(ts,b) + 1;
    end

    % — Propeller blades into bins ——
    for p = 1:4
        for bl = 1:2
            fd_bl = fd_blade(p,bl,i);
            if fd_bl < fd_min_bin || fd_bl > fd_max_bin, continue; end
            b = get_b(fd_bl);
            bin_W(ts,b)  = bin_W(ts,b)  + Pr_blade_W(p,bl,i);
            bin_ct(ts,b) = bin_ct(ts,b) + 1;
        end
    end
end

bin_dB  = 10*log10(bin_W);    % bins initialised at Pn_W so this is safe
bPmin   = Pn_dB;
bPmax   = max(bin_dB(:));

fprintf('  Occupied bins: %d / %d  |  Peak: %.2f dBW\n\n', ...
        sum(bin_ct(:)>0), N_time_slots*N_bins, bPmax);

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 11 — PPI SIMULATION (combined power)
%  ───────────────────────────────────────────────────────────────────────────
Rmax = 4500;  Nr = 400;  Nth = 1440;  Nr_w = 3;
R_vec  = linspace(0,Rmax,Nr);
RA_vec = linspace(0,360,Nth);
[RA_grid,R_grid] = meshgrid(RA_vec,R_vec);
X_grid = R_grid.*sind(RA_grid);
Y_grid = R_grid.*cosd(RA_grid);
Pr_ppi_dB = Pn_dB*ones(Nr,Nth);

rotation_rpm    = 20;
rotation_period = 60/rotation_rpm;
rotation_rate   = 360/rotation_period;

dt_ppi   = (360/Nth/rotation_rate)/2;
time_ppi = 0:dt_ppi:flight_time;

fprintf('  Running PPI simulation...\n');

for step = 1:length(time_ppi)
    t_c = time_ppi(step);
    [~,qi] = min(abs(t_plot - t_c));
    if ~valid(qi), continue; end

    xi=xt_log(qi);  yi=yt_log(qi);  Rpl=Rpl_log(qi);
    if Rpl<10, continue; end

    % Beam alignment check
    ant_az  = mod(rotation_rate*t_c,360);
    tgt_az  = mod(atan2d(xi,yi),360);
    daz     = mod(ant_az-tgt_az+180,360)-180;
    if abs(daz)>90, continue; end

    u_az = pi*Da*sind(daz);
    g_az = (abs(u_az)<1e-9)+(abs(u_az)>=1e-9)*(sin(u_az)/u_az)^2;
    if g_az<1e-12, continue; end

    % Combined power at this PPI step (incoherent)
    Pr_ppi_W  = Pr_total_W(qi);
    Pr_ppi_comb = max(10*log10(Pr_ppi_W) + 10*log10(g_az), Pn_dB);

    [~,ia] = min(abs(RA_vec-ant_az));
    [~,ir] = min(abs(R_vec-Rpl));
    ri = max(1,ir-Nr_w):min(Nr,ir+Nr_w);
    Pr_ppi_dB(ri,ia) = max(Pr_ppi_dB(ri,ia), Pr_ppi_comb);
end
fprintf('  PPI complete.\n\n');

%% ───────────────────────────────────────────────────────────────────────────
%  SECTION 12 — CONSOLE SUMMARY
%  ───────────────────────────────────────────────────────────────────────────
sigma_pos = sigma_body_log(sigma_body_log > 1e-12);

fprintf('══════════════════════════════════════════════════════════════\n');
fprintf('  COMBINED SIMULATION SUMMARY\n');
fprintf('══════════════════════════════════════════════════════════════\n');
fprintf('  BODY RCS  :  max %.2f dBsm | mean %.2f dBsm\n', ...
        10*log10(max(sigma_body_log)), 10*log10(mean(sigma_pos)));
fprintf('  BODY Pr   :  max %.2f dBW  | noise %.2f dBW\n', ...
        max(Pr_body_dB(valid)), Pn_dB);
fprintf('  PROP Pr   :  max %.2f dBW  (8 blades, incoherent sum)\n', ...
        max(Pr_prop_dB(valid)));
fprintf('  TOTAL Pr  :  max %.2f dBW  | dynamic range %.2f dB\n', ...
        max(Pr_total_dB(valid)), max(Pr_total_dB(valid))-Pn_dB);
fprintf('  PEAK BINNED: %.2f dBW\n', bPmax);
fprintf('══════════════════════════════════════════════════════════════\n\n');

%% ═══════════════════════════════════════════════════════════════════════════
%  FIGURES
%% ═══════════════════════════════════════════════════════════════════════════

%% ─── FIGURE 1: PPI DISPLAY (combined) ────────────────────────────────────
fig1 = figure('Color','w','Position',[40 40 1200 950]);
surf(X_grid/1000,Y_grid/1000,zeros(size(X_grid)),Pr_ppi_dB,...
     'EdgeColor','none','FaceColor','interp');
view(2); hold on; axis equal;
colormap(jet(256));
caxis([Pn_dB-3, max(Pr_ppi_dB(:))]);
cb1=colorbar;
ylabel(cb1,'Received Power (dBW)','Color','k','FontSize',12,'FontWeight','bold');
set(cb1,'Color','k');
xlabel('X (km) →  East', 'Color','k','FontSize',14,'FontWeight','bold');
ylabel('Y (km) →  North','Color','k','FontSize',14,'FontWeight','bold');
set(gca,'Color','w','XColor','k','YColor','k','FontSize',12);
grid on; set(gca,'GridColor','w','GridAlpha',0.3);
plot3([-Rmax Rmax]/1000,[0 0],[1 1],'w-','LineWidth',1.5);
plot3([0 0],[-Rmax Rmax]/1000,[1 1],'w-','LineWidth',1.5);
plot3(0,0,2,'wo','MarkerSize',16,'MarkerFaceColor','w','LineWidth',2);
text(0.12,-0.15,2,'RADAR','Color','w','FontSize',11,'FontWeight','bold');
% ---- Title (two lines) ----
title({'Radar PPI Display', 'NORTH'}, ...
      'Color', 'k', 'FontSize', 16, 'FontWeight', 'bold');

% ---- Direction Labels (smaller and moved inward) ----
label_r = 0.85 * Rmax / 1000;   % more inward than before
dir_fs  = 12;                   % smaller font size

text(0, label_r, 1, 'NORTH', ...
    'Color', 'k', 'FontSize', dir_fs, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');

text(label_r, 0, 1, 'EAST', ...
    'Color', 'k', 'FontSize', dir_fs, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');

text(0, -label_r, 1, 'SOUTH', ...
    'Color', 'k', 'FontSize', dir_fs, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');

text(-label_r, 0, 1, 'WEST', ...
    'Color', 'k', 'FontSize', dir_fs, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle');
xlim([-Rmax Rmax]/1000);  ylim([-Rmax Rmax]/1000);

%% ─── FIGURE 2: CONTINUOUS DOPPLER — body + blades, separate colours ──────

Pr_blade_dB = 10*log10(Pr_blade_W);
cmap_c = jet(256);
Pr_bl_min = Pn_dB;
Pr_bl_max = max(Pr_blade_dB(:));
fd_ylim = (fd_body_max + fd_blade_amp)*1.15;

fig2 = figure('Color','k','Position',[60 60 1600 880]);
ax2  = axes('Parent',fig2,'Color','k');
hold(ax2,'on');

% Blade traces (jet, scaled to blade power)
for p = 1:4
    for bl = 1:2
        fdt = squeeze(fd_blade(p,bl,:))';
        Prt = squeeze(Pr_blade_dB(p,bl,:))';
        for seg = 1:N_plot-1
            if ~valid(seg)||~valid(seg+1), continue; end
            cn   = max(0,min(1,(mean([Prt(seg),Prt(seg+1)])-Pr_bl_min)/(Pr_bl_max-Pr_bl_min+eps)));
            cidx = max(1,min(256,round(cn*255)+1));
            plot(ax2,[t_plot(seg),t_plot(seg+1)],[fdt(seg),fdt(seg+1)], ...
                 '-','Color',cmap_c(cidx,:),'LineWidth',1.2);
        end
    end
end

% Body Doppler — bright white line on top
for seg = 1:N_plot-1
    if ~valid(seg)||~valid(seg+1), continue; end
    plot(ax2,[t_plot(seg),t_plot(seg+1)],[fd_body(seg),fd_body(seg+1)], ...
         'w-','LineWidth',2.0);
end

% Invisible scatter to anchor colorbar
t_dummy  = linspace(0,flight_time,100);
fd_dummy = linspace(-fd_ylim,fd_ylim,100);
sc=scatter(ax2,t_dummy,fd_dummy,1,linspace(Pr_bl_min,Pr_bl_max,100),'filled');
sc.Visible='off';
colormap(ax2,jet(256));
cb2=colorbar(ax2);
caxis(ax2,[Pr_bl_min,Pr_bl_max]);
ylabel(cb2,'Blade P_r (dBW)','FontSize',11,'FontWeight','bold','Color','w');
set(cb2,'Color','w');

yline(ax2,0,'Color',[0.5 0.5 0.5],'LineStyle','--','LineWidth',1.5);
xline(ax2,flight_time,'Color',[0.5 0.5 0.5],'LineStyle','--','LineWidth',1.5);

% Legend handles
h_body  = plot(ax2,NaN,NaN,'w-','LineWidth',2.5);
h_blade = plot(ax2,NaN,NaN,'-','Color',[0 0.6 1],'LineWidth',1.5);
legend(ax2,[h_body,h_blade],{'Body Doppler (white)','Blade micro-Doppler (jet = P_r)'}, ...
       'Location','northeast','FontSize',11,'TextColor','w','Color','k','Box','on');

xlabel(ax2,'Time (s)','FontSize',14,'FontWeight','bold','Color','w');
ylabel(ax2,'Doppler Frequency  f_d (Hz)','FontSize',14,'FontWeight','bold','Color','w');
title(ax2, ...
    {sprintf('Combined Doppler — Body (white) + Propeller Micro-Doppler (colour) | v=%.0f m/s | CST RCS', target_speed); ...
     sprintf('Body f_{d,max}=±%.0f Hz | Micro-Doppler ±%.0f Hz | RPM=%d | Blade=%.0f mm', ...
             fd_body_max, fd_blade_amp, propeller_rpm, blade_length*1000)}, ...
    'FontSize',13,'FontWeight','bold','Color','w');
set(ax2,'XColor','w','YColor','w','FontSize',12,'Layer','top');
xlim(ax2,[0,flight_time]);
ylim(ax2,[-fd_ylim,fd_ylim]);
grid(ax2,'on');  set(ax2,'GridColor',[0.3 0.3 0.3],'GridAlpha',0.5);
box(ax2,'on');   hold(ax2,'off');

%% ─── FIGURE 3: BINNED TIME-DOPPLER MAP (combined — key report figure) ────

cmap_b   = jet(256);
cn_mat   = (bin_dB-bPmin)./(bPmax-bPmin+eps);
cn_mat   = max(0,min(1,cn_mat));
cidx_mat = max(1,min(256,round(cn_mat*255)+1));

fig3 = figure('Color','w','Position',[80 80 1600 780]);
ax3  = axes('Parent',fig3);
hold(ax3,'on');

% Paint all bins — noise-floor colour for empty bins, signal colour for occupied
for ts = 1:N_time_slots
    tL=t_edges(ts);   tR=t_edges(ts+1);
    for b = 1:N_bins
        fB=bin_edges(b);  fT=bin_edges(b+1);
        fill(ax3,[tL tR tR tL],[fB fB fT fT], ...
             cmap_b(cidx_mat(ts,b),:),'EdgeColor','none');
    end
end

% Reference lines
yline(ax3,0,'w--','LineWidth',2.0);
xline(ax3,flight_time,'w--','LineWidth',1.8);
text(ax3,flight_time+flight_time*0.005,fd_max_bin*0.80, ...
     sprintf('End of\nflight\nt=%.1fs',flight_time), ...
     'Color','w','FontSize',9,'FontWeight','bold');

% Annotation: mark the expected micro-Doppler sideband extent

% Colorbar
scatter(ax3,t_centers(1),  bin_centers(1),  1,bPmin,'filled','Visible','off');
scatter(ax3,t_centers(end),bin_centers(end), 1,bPmax,'filled','Visible','off');
colormap(ax3,jet(256));
cb3=colorbar(ax3);
caxis(ax3,[bPmin,bPmax]);
ylabel(cb3,'Received Power P_r (dBW)','FontSize',11,'FontWeight','bold');

tick_step = max(500,round(fd_max_bin/5/500)*500);
yticks(ax3,fd_min_bin:tick_step:fd_max_bin);
ax3.YAxis.Exponent=0;
xlabel(ax3,'Time (s)','FontSize',13,'FontWeight','bold');
ylabel(ax3,'Doppler Frequency  f_d (Hz)','FontSize',13,'FontWeight','bold');
title(ax3, ...
    {sprintf('Combined Time-Doppler Power Map | Body + Propellers | %d×%d bins | CST RCS + Attitude',N_bins,N_time_slots); ...
     sprintf('v=%.0f m/s | RPM=%d | Bin=%.1f Hz | Noise Floor=%.1f dBW | Body central line + micro-Doppler sidebands', ...
             target_speed,propeller_rpm,bin_width,Pn_dB)}, ...
    'FontSize',16,'FontWeight','bold');
set(ax3,'Color',cmap_b(1,:),'XColor','k','YColor','k','FontSize',11);
xlim(ax3,[0,flight_time]);  ylim(ax3,[fd_min_bin,fd_max_bin]);
box(ax3,'on');  hold(ax3,'off');

%% ─── FIGURE 4: BODY vs PROPELLER POWER COMPARISON ────────────────────────
fig4 = figure('Color','w','Position',[100 100 1400 550]);
ax4  = axes('Parent',fig4);
hold(ax4,'on');

t_v = t_plot(valid);
plot(ax4, t_v, Pr_total_dB(valid), 'k-',  'LineWidth',2.0,'DisplayName','Total (body+prop)');
plot(ax4, t_v, Pr_body_dB(valid),  'b-',  'LineWidth',1.5,'DisplayName','Body only');
plot(ax4, t_v, Pr_prop_dB(valid),  'r--', 'LineWidth',1.5,'DisplayName','Propellers only (8 blades)');
yline(ax4, Pn_dB, 'k:','LineWidth',1.5,'DisplayName',sprintf('Noise floor (%.1f dBW)',Pn_dB));

legend(ax4,'Location','best','FontSize',11,'Box','on');
xlabel(ax4,'Time (s)','FontSize',13,'FontWeight','bold');
ylabel(ax4,'Received Power P_r (dBW)','FontSize',13,'FontWeight','bold');
title(ax4, ...
    {sprintf('Received Power Comparison: Body vs Propellers | v=%.0f m/s | CST RCS + Attitude', target_speed); ...
     'Black = combined (incoherent sum)  |  Blue = body alone  |  Red = all propellers'}, ...
    'FontSize',12,'FontWeight','bold');
grid(ax4,'on');  box(ax4,'on');
set(ax4,'FontSize',11);
xlim(ax4,[0,flight_time]);
hold(ax4,'off');

%% ─── FIGURE 5: RCS ALONG PATH — body vs propeller ────────────────────────

sigma_prop_log = zeros(1,N_plot);
for i = 1:N_plot
    if valid(i)
        sigma_prop_log(i) = mean(Pr_blade_W(:,:,i),'all') / ...
            max((Pt*G_el^2*lambda^2*Fp4)/((4*pi)^3*Rpl_log(i)^4), eps);
        % Approximate inversion — recovers mean blade sigma at that range
    end
end

fig5 = figure('Color','w','Position',[120 120 1400 480]);
ax5  = axes('Parent',fig5);
hold(ax5,'on');
plot(ax5, t_v, 10*log10(max(sigma_body_log(valid),1e-12)), 'b-',  'LineWidth',1.5,'DisplayName','Body RCS');
plot(ax5, t_v, 10*log10(max(sigma_prop_log(valid),1e-12)), 'r--', 'LineWidth',1.5,'DisplayName','Prop RCS (mean blade)');
legend(ax5,'Location','best','FontSize',11);
xlabel(ax5,'Time (s)','FontSize',13,'FontWeight','bold');
ylabel(ax5,'RCS \sigma (dBsm)','FontSize',13,'FontWeight','bold');
title(ax5, ...
    {sprintf('CST RCS Variation Along Flight Path | v=%.0f m/s | 9 GHz', target_speed); ...
     'RCS changes as aspect angle (θ, φ) in body frame changes with drone position and attitude'}, ...
    'FontSize',12,'FontWeight','bold');
grid(ax5,'on');  box(ax5,'on');
set(ax5,'FontSize',11);
xlim(ax5,[0,flight_time]);
hold(ax5,'off');

%% ─── FIGURE 6: FLIGHT PATH COLOURED BY TOTAL RECEIVED POWER ─────────────
fig6 = figure('Color','w','Position',[140 140 1000 800]);
scatter(xt_log(valid)/1000, yt_log(valid)/1000, 15, Pr_total_dB(valid), 'filled');
colormap(jet);
cb6=colorbar;
ylabel(cb6,'Total P_r (dBW)','FontSize',12,'FontWeight','bold');
hold on;
plot(0,0,'r^','MarkerSize',15,'MarkerFaceColor','r');
text(0.05,-0.1,'RADAR','Color','r','FontSize',12,'FontWeight','bold');
plot(xt_log(find(valid,1))/1000, yt_log(find(valid,1))/1000, ...
     'go','MarkerSize',12,'MarkerFaceColor','g','LineWidth',2);
plot(xt_log(find(valid,1,'last'))/1000, yt_log(find(valid,1,'last'))/1000, ...
     'rs','MarkerSize',12,'MarkerFaceColor','r','LineWidth',2);
text(xt_log(find(valid,1))/1000+0.05,    yt_log(find(valid,1))/1000,    'START','Color','g','FontSize',10,'FontWeight','bold');
text(xt_log(find(valid,1,'last'))/1000+0.05, yt_log(find(valid,1,'last'))/1000,'END','Color','r','FontSize',10,'FontWeight','bold');
xlabel('X (km) →  East', 'FontSize',14,'FontWeight','bold');
ylabel('Y (km) →  North','FontSize',14,'FontWeight','bold');
title(sprintf('Flight Path — Total Received Power (Body + Propellers) | v=%.0f m/s | 9 GHz', target_speed), ...
      'FontSize',13,'FontWeight','bold');
grid on; axis equal; set(gca,'FontSize',12);

%% ═══════════════════════════════════════════════════════════════════════════
%  LOCAL FUNCTIONS
%% ═══════════════════════════════════════════════════════════════════════════

function [theta_cst, phi_cst] = world_to_cst_angles(xt, yt, zt, hr, vx, vy, pitch_r, roll_r)


    Vgx = -xt;   Vgy = -yt;   Vgz = hr - zt;
    R   = sqrt(Vgx^2 + Vgy^2 + Vgz^2);
    if R < 1e-6,  theta_cst=90;  phi_cst=0;  return;  end

    % YAW
    psi=atan2(vy,vx);  cp=cos(psi);  sp=sin(psi);
    V1x= Vgx*cp+Vgy*sp;  V1y=-Vgx*sp+Vgy*cp;  V1z=Vgz;

    % PITCH
    cp2=cos(pitch_r);  sp2=sin(pitch_r);
    V2x= V1x*cp2+V1z*sp2;  V2y=V1y;  V2z=-V1x*sp2+V1z*cp2;

    % ROLL
    cr=cos(roll_r);  sr=sin(roll_r);
    Vbx=V2x;  Vby=V2y*cr-V2z*sr;  Vbz=V2y*sr+V2z*cr;

    theta_cst = acosd(max(-1,min(1, Vbz/R)));
    phi_cst   = mod(atan2d(Vby,Vbx),360);
end