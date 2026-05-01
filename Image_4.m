%% ============================================================
%  Fig. 4.4 — Path-sampled drone-body RCS at 9 GHz and 50 GHz

%% ============================================================
clear; clc; close all;

%% ---------- CST RCS tables ----------
file9  = 'drone_results_dbm2.txt';
file50 = 'Drone50GHZ.txt';

opts9  = detectImportOptions(file9 ,'FileType','text');
opts9.DataLines = [3 Inf]; opts9.VariableNamesLine = 0;
opts9.Delimiter = {' ','\t'}; opts9.ConsecutiveDelimitersRule = 'join';
opts9.ExtraColumnsRule = 'ignore';
opts50 = opts9;

D9  = readmatrix(file9 , opts9);
D50 = readmatrix(file50, opts50);

F9  = scatteredInterpolant(D9(:,1) , D9(:,2) , 10.^(D9(:,3) /10), 'linear','nearest');
F50 = scatteredInterpolant(D50(:,1), D50(:,2), 10.^(D50(:,3)/10), 'linear','nearest');

%% ---------- Geometry / radar (body-only configuration) ----------
hr        = 150;    zt = 250;
v_target  = 40;
% Drag-area for body-only run (matches drone_bpdy_conversion.m & drone_50_Ghz.m)
rho       = 1.225;  m_drone = 1.0;  g = 9.81;
Cd        = 0.8;    A_frontal = 0.15309 * 0.03;
Cd_A      = Cd * A_frontal;             % = 0.00367 m^2

max_pitch = deg2rad(50);
max_roll  = deg2rad(60);

%% ---------- Flight path ----------
wpx = [1000  800  400  0  -300  -600  -400  -200  -500  -800  -3000];
wpy = [1000 1400 1600 1200 800   500   200  -200  -600  -800  -2000];
N_path = 5000;
t_wp   = linspace(0,1,numel(wpx));
t_fine = linspace(0,1,N_path);
x = spline(t_wp,wpx,t_fine);
y = spline(t_wp,wpy,t_fine);

ds = sqrt(diff(x).^2 + diff(y).^2);
s  = [0 cumsum(ds)];
t_axis = s / v_target;

% velocity unit-vectors
vx = zeros(1,N_path); vy = zeros(1,N_path);
for i = 1:N_path
    if     i==1,      dx=x(2)-x(1);     dyv=y(2)-y(1);
    elseif i==N_path, dx=x(end)-x(end-1); dyv=y(end)-y(end-1);
    else,             dx=x(i+1)-x(i-1); dyv=y(i+1)-y(i-1);
    end
    tl = sqrt(dx^2+dyv^2)+eps;
    vx(i) = v_target*dx/tl;  vy(i) = v_target*dyv/tl;
end

%% ---------- Attitude (project's exact pipeline) ----------
ax = zeros(1,N_path); ay = zeros(1,N_path);
for i = 2:N_path-1
    dt_local = ds(i) / (v_target+eps);
    ax(i) = (vx(i+1)-vx(i-1))/(2*dt_local);
    ay(i) = (vy(i+1)-vy(i-1))/(2*dt_local);
end
ax(1)=ax(2); ax(end)=ax(end-1); ay(1)=ay(2); ay(end)=ay(end-1);

pitch_p = zeros(1,N_path);  roll_p = zeros(1,N_path);
for i = 1:N_path
    spd = sqrt(vx(i)^2 + vy(i)^2);
    if spd<0.1, continue; end
    ux = vx(i)/spd;  uy = vy(i)/spd;

    F_drag       = 0.5 * rho * spd^2 * Cd_A;
    pitch_raw    = -atan2(F_drag, m_drone*g);   % nose-down negative
    pitch_p(i)   = max(pitch_raw, -max_pitch);

    a_lat        = -ax(i)*uy + ay(i)*ux;
    roll_raw     = atan2(a_lat, g);
    roll_p(i)    = max(-max_roll, min(max_roll, roll_raw));
end
roll_p = movmean(roll_p, 15);
roll_p = max(-max_roll, min(max_roll, roll_p));

%% ---------- World→CST angles, exactly as the project does ----------
theta_cst = zeros(1,N_path);
phi_cst   = zeros(1,N_path);
for k = 1:N_path
    [theta_cst(k), phi_cst(k)] = world_to_cst_angles( ...
        x(k), y(k), zt, hr, vx(k), vy(k), pitch_p(k), roll_p(k) );
end

rcs9_path  = 10*log10( max( F9 (theta_cst, phi_cst), 1e-12 ) );
rcs50_path = 10*log10( max( F50(theta_cst, phi_cst), 1e-12 ) );

%% ---------- Verification ----------
fprintf('--- Body path-sampled RCS ---\n');
fprintf(' 9 GHz  : max %6.2f dBsm | mean %6.2f dBsm | min %6.2f dBsm\n', ...
    max(rcs9_path),  10*log10(mean(10.^(rcs9_path /10))), min(rcs9_path ));
fprintf(' 50 GHz : max %6.2f dBsm | mean %6.2f dBsm | min %6.2f dBsm\n', ...
    max(rcs50_path), 10*log10(mean(10.^(rcs50_path/10))), min(rcs50_path));
fprintf(' Pitch range: %.1f° to %.1f°\n', rad2deg(min(pitch_p)), rad2deg(max(pitch_p)));
fprintf(' Roll  range: %.1f° to %.1f°\n', rad2deg(min(roll_p)),  rad2deg(max(roll_p)));

%% ---------- Plot ----------
figure('Color','w','Position',[100 100 950 460]);
plot(t_axis, rcs9_path , 'LineWidth',1.4,'DisplayName','9 GHz' );  hold on;
plot(t_axis, rcs50_path, 'LineWidth',1.4,'DisplayName','50 GHz');
grid on; box on;
xlabel('Flight time (s)');
ylabel('Drone body RCS (dBsm)');
title('Drone-Body RCS Comparison: 9 GHz vs 50 GHz');
legend('Location','best');
ylim([-45 5]); xlim([0 max(t_axis)]);
set(gca,'FontSize',11);
% exportgraphics(gcf,'Fig_4_4_pathRCS.png','Resolution',300);

%% ============================================================
%  Local function — IDENTICAL to drone_bpdy_conversion.m
%% ============================================================
function [th,ph] = world_to_cst_angles(xt,yt,zt,hr,vx_n,vy_n,pitch_r,roll_r)
    Vgx = -xt;    Vgy = -yt;    Vgz = hr - zt;
    R   = sqrt(Vgx^2 + Vgy^2 + Vgz^2);
    if R < 1e-6, th = 90; ph = 0; return; end

    % Yaw
    psi = atan2(vy_n, vx_n);
    cp = cos(psi); sp = sin(psi);
    V1x =  Vgx*cp + Vgy*sp;
    V1y = -Vgx*sp + Vgy*cp;
    V1z =  Vgz;

    % Pitch about body Y
    c = cos(pitch_r); s = sin(pitch_r);
    V2x =  V1x*c + V1z*s;
    V2y =  V1y;
    V2z = -V1x*s + V1z*c;

    % Roll about body X
    c = cos(roll_r); s = sin(roll_r);
    Vbx =  V2x;
    Vby =  V2y*c - V2z*s;
    Vbz =  V2y*s + V2z*c;

    th = acosd( max(-1, min(1, Vbz/R)) );
    ph = mod( atan2d(Vby, Vbx), 360 );
end