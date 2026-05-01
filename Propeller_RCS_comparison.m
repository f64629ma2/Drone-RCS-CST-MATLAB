%% ============================================================
%  Path-sampled propeller RCS at 9 GHz and 50 GHz
%  Robust reader version — works for any 3-column CST .txt

clear; clc; close all;

%% ---------- CST propeller RCS tables ----------
file9  = 'propeller_db_m2.txt';
file50 = 'Propeller50GHZ.txt';

D9  = read_cst_table(file9);    % [theta_deg phi_deg RCS_dBsm]
D50 = read_cst_table(file50);

fprintf('  9 GHz file: %d rows | RCS range %.2f to %.2f dBsm\n', ...
    size(D9,1),  min(D9(:,3)),  max(D9(:,3)));
fprintf(' 50 GHz file: %d rows | RCS range %.2f to %.2f dBsm\n', ...
    size(D50,1), min(D50(:,3)), max(D50(:,3)));

F9  = scatteredInterpolant(D9(:,1) , D9(:,2) , 10.^(D9(:,3) /10), 'linear','nearest');
F50 = scatteredInterpolant(D50(:,1), D50(:,2), 10.^(D50(:,3)/10), 'linear','nearest');

%% ---------- Geometry (propeller-run configuration) ----------
hr = 150;    zt = 250;
v_target = 40;
rho = 1.225; m_drone = 1.0; g = 9.81;

% Propeller-run drag area: Cd*A = 0.00751 m^2 (matches propellerconversion.m
% and Propeller_50Ghz.m, giving the reported pitch of -36.9 deg).
% Set Cd*A directly so we don't have to factor it.
Cd_A = 0.00751;

max_pitch = deg2rad(50);
max_roll  = deg2rad(60);


wpx = [1000  800  400  0  -300  -600  -400  -200  -500  -800  -3000];
wpy = [1000 1400 1600 1200 800   500   200  -200  -600  -800  -2000];
N_path = 5000;
t_wp   = linspace(0,1,numel(wpx));
t_fine = linspace(0,1,N_path);
x = spline(t_wp, wpx, t_fine);
y = spline(t_wp, wpy, t_fine);

ds = sqrt(diff(x).^2 + diff(y).^2);
s  = [0 cumsum(ds)];
t_axis = s / v_target;

vx = zeros(1,N_path); vy = zeros(1,N_path);
for i = 1:N_path
    if     i==1,      dx=x(2)-x(1);     dyv=y(2)-y(1);
    elseif i==N_path, dx=x(end)-x(end-1); dyv=y(end)-y(end-1);
    else,             dx=x(i+1)-x(i-1); dyv=y(i+1)-y(i-1);
    end
    tl = sqrt(dx^2+dyv^2)+eps;
    vx(i) = v_target*dx/tl;
    vy(i) = v_target*dyv/tl;
end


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

    F_drag     = 0.5 * rho * spd^2 * Cd_A;
    pitch_raw  = -atan2(F_drag, m_drone*g);
    pitch_p(i) = max(pitch_raw, -max_pitch);

    a_lat      = -ax(i)*uy + ay(i)*ux;
    roll_raw   = atan2(a_lat, g);
    roll_p(i)  = max(-max_roll, min(max_roll, roll_raw));
end
roll_p = movmean(roll_p, 15);
roll_p = max(-max_roll, min(max_roll, roll_p));

%% ---------- World→CST angles, project's exact pipeline ----------
theta_cst = zeros(1,N_path);  phi_cst = zeros(1,N_path);
for k = 1:N_path
    [theta_cst(k), phi_cst(k)] = world_to_cst_angles( ...
        x(k), y(k), zt, hr, vx(k), vy(k), pitch_p(k), roll_p(k));
end

rcs9_path  = 10*log10( max( F9 (theta_cst, phi_cst), 1e-12 ) );
rcs50_path = 10*log10( max( F50(theta_cst, phi_cst), 1e-12 ) );

%% ---------- Verification ----------
fprintf('\n--- Propeller path-sampled RCS (single propeller) ---\n');
fprintf(' Pitch (constant cruise): %.1f deg\n', rad2deg(mean(pitch_p)));
fprintf(' 9 GHz  : max %6.2f dBsm | mean %6.2f dBsm | min %6.2f dBsm\n', ...
    max(rcs9_path),  10*log10(mean(10.^(rcs9_path /10))), min(rcs9_path ));
fprintf(' 50 GHz : max %6.2f dBsm | mean %6.2f dBsm | min %6.2f dBsm\n', ...
    max(rcs50_path), 10*log10(mean(10.^(rcs50_path/10))), min(rcs50_path));

%% ---------- Plot ----------
figure('Color','w','Position',[100 100 950 460]);
plot(t_axis, rcs9_path , 'LineWidth',1.4,'DisplayName','9 GHz' );  hold on;
plot(t_axis, rcs50_path, 'LineWidth',1.4,'DisplayName','50 GHz');
grid on; box on;
xlabel('Flight time, t (s)');
ylabel('Path-sampled propeller RCS (dBsm)');
title('Path-sampled single-propeller RCS along the flight trajectory at 9 GHz and 50 GHz');
legend('Location','best');
ylim([-80 0]); xlim([0 max(t_axis)]);
set(gca,'FontSize',11);
% exportgraphics(gcf,'Fig_propeller_pathRCS.png','Resolution',300);

%% ============================================================
%  LOCAL FUNCTIONS
%% ============================================================

function M = read_cst_table(filename)

    fid = fopen(filename,'r');
    if fid < 0
        error('read_cst_table:fileNotFound', ...
              'Cannot open file "%s" in:\n  %s', filename, pwd);
    end
    cleanup = onCleanup(@() fclose(fid));

    rows = zeros(0,3);
    while ~feof(fid)
        line = fgetl(fid);
        if ~ischar(line),  continue; end
        v = sscanf(line, '%f');
        if numel(v) >= 3
            rows(end+1,:) = v(1:3).';   %#ok<AGROW>
        end
    end

    if isempty(rows)
        error('read_cst_table:emptyFile', ...
              'No numeric rows found in "%s".', filename);
    end
    M = rows;
end

% ---------------------------------------------------------------
function [th,ph] = world_to_cst_angles(xt,yt,zt,hr,vx_n,vy_n,pitch_r,roll_r)
%  Identical to drone_bpdy_conversion.m / drone_50_Ghz.m
    Vgx = -xt; Vgy = -yt; Vgz = hr - zt;
    R   = sqrt(Vgx^2 + Vgy^2 + Vgz^2);
    if R < 1e-6, th = 90; ph = 0; return; end

    psi = atan2(vy_n, vx_n);
    cp = cos(psi); sp = sin(psi);
    V1x =  Vgx*cp + Vgy*sp;
    V1y = -Vgx*sp + Vgy*cp;
    V1z =  Vgz;

    c = cos(pitch_r); s = sin(pitch_r);
    V2x =  V1x*c + V1z*s;
    V2y =  V1y;
    V2z = -V1x*s + V1z*c;

    c = cos(roll_r); s = sin(roll_r);
    Vbx =  V2x;
    Vby =  V2y*c - V2z*s;
    Vbz =  V2y*s + V2z*c;

    th = acosd( max(-1, min(1, Vbz/R)) );
    ph = mod( atan2d(Vby, Vbx), 360 );
end