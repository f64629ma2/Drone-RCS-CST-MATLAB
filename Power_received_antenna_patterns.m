%% ============================================================
%% RADAR ANALYSIS - FIGURE 1 & FIGURE 2
%% ============================================================

clear; clc; close all;



Pt = 25000;                % Transmit power (W)
f = 9e9;                   % Frequency (Hz)
lambda = 3e8 / f;          % Wavelength (m) = 0.0333 m
sigma = 1000;              % Target RCS (m²)

hr = 150;                  % Radar height (m)
ht = 250;                  % Target height (m)

reflection_mag = 0.7;
reflection_sign = -1;
reflection = reflection_sign * reflection_mag;

k = 1.38e-23; T = 295; B = 1e6;
Pn = k * T * B;
Pn_dB = 10*log10(Pn);

Gdash = 1000;              % Boresight gain (30 dB)
D_elev_m = 0.3;
D_azim_m = 4.0;
De = D_elev_m / lambda;
Da = D_azim_m / lambda;

k0 = 2*pi/lambda;

fprintf('========================================\n');
fprintf('    RADAR SYSTEM PARAMETERS\n');
fprintf('========================================\n');
fprintf('Transmit power:    %.0f W (%.1f dBW)\n', Pt, 10*log10(Pt));
fprintf('Frequency:         %.2f GHz\n', f/1e9);
fprintf('Wavelength:        %.4f m\n', lambda);
fprintf('Boresight gain:    %.0f (%.1f dB)\n', Gdash, 10*log10(Gdash));
fprintf('Radar height:      %.0f m\n', hr);
fprintf('Target height:     %.0f m\n', ht);
fprintf('Noise floor:       %.2f dBW\n', Pn_dB);
fprintf('========================================\n\n');

%% ============================================================
%% PART 2: CALCULATE RECEIVED POWER VS RANGE (FIGURE 1)
%% ============================================================

R = linspace(100, 50000, 10000);

% Elevation pattern vs range
theta_e = atan2((ht - hr), R);
u_elev = pi * De .* sin(theta_e);
g_v_elev = sin(u_elev) ./ u_elev;
g_v_elev(isnan(g_v_elev)) = 1;
g_elev = abs(g_v_elev).^2;
G_elev = Gdash .* g_elev;
GtGr_range = (G_elev).^2;

% Free-space received power
Pr_fs = (Pt .* GtGr_range .* lambda.^2 .* sigma) ./ ((4*pi).^3 .* R.^4);

% Two-ray propagation
dd = sqrt(R.^2 + (ht - hr).^2);
di = sqrt(R.^2 + (ht + hr).^2);
Ed = (1./dd) .* exp(-1j*k0*dd);
Ei = reflection * (1./di) .* exp(-1j*k0*di);
F_amp = abs(Ed + Ei) ./ abs(Ed);
Fpow4 = F_amp.^4;
Pr_twoRay = Pr_fs .* Fpow4;

%% ============================================================
%% PART 3: PLOT FIGURE 1
%% ============================================================

figure(1);
set(gcf, 'Position', [50 100 1200 600], 'Color', 'w');

Pr_dB = 10*log10(Pr_twoRay + eps);
Pr_fs_dB = 10*log10(Pr_fs + eps);

plot(R/1000, Pr_dB, 'b-', 'LineWidth', 2); hold on;
plot(R/1000, Pr_fs_dB, 'k-', 'LineWidth', 1.5);
yline(Pn_dB, 'r--', 'LineWidth', 2);

grid on; box on;
xlabel('Range (km)', 'FontWeight', 'bold', 'FontSize', 12);
ylabel('Received Power (dBW)', 'FontWeight', 'bold', 'FontSize', 12);
title('Received Power vs Range with Elevation Pattern and Two-Ray Propagation', 'FontSize', 14);
legend('Total received power (pattern + two-ray)', 'Received power with elevation pattern only', 'Noise floor', 'Location', 'southwest');
xlim([0 50]);

%% ============================================================
%% PART 4: ANTENNA GAIN PATTERNS (FIGURE 2)
%% ============================================================

theta = linspace(-pi/2, pi/2, 4000);
theta_deg = theta * 180/pi;

% Azimuth pattern
u_a = pi * Da .* sin(theta);
g_a = sin(u_a) ./ u_a;
g_a(isnan(g_a)) = 1;
G_a = abs(g_a).^2;
G_a_dB = 10*log10(G_a);

% Elevation pattern
u_e = pi * De .* sin(theta);
g_e = sin(u_e) ./ u_e;
g_e(isnan(g_e)) = 1;
G_e = abs(g_e).^2;
G_e_dB = 10*log10(G_e);

%% ============================================================
%% PART 5: PLOT FIGURE 2
%% ============================================================

figure(2);
set(gcf, 'Position', [100 150 1200 600], 'Color', 'w');

plot(theta_deg, G_a_dB, 'b-', 'LineWidth', 2); hold on;
plot(theta_deg, G_e_dB, 'r-', 'LineWidth', 2);

grid on; box on;
xlabel('Angle (degrees)', 'FontWeight', 'bold', 'FontSize', 12);
ylabel('Normalized Gain (dB)', 'FontWeight', 'bold', 'FontSize', 12);
title('Antenna Gain Patterns: Azimuth vs Elevation', 'FontSize', 14);
legend('Azimuth (D = 4.0 m)', 'Elevation (D = 0.3 m)', 'Location', 'best');
xlim([-90 90]); ylim([-60 5]);

%% ============================================================
%% PART 6: QUERY PARAMETERS (EDIT THESE VALUES)
%% ============================================================

R_query = 1398 ;         % Range (m)
az_angle_input = 0;        % Azimuth offset angle (deg) - 0 = max gain
el_angle_input = 4.04;     % Elevation angle (deg)

%% ============================================================
%% PART 7: CALCULATE AT SPECIFIED POINT
%% ============================================================

% Find nearest range
[~, iR] = min(abs(R - R_query));
R_actual = R(iR);

% ---- AZIMUTH GAIN ----
u_az_user = pi * Da * sind(az_angle_input);
if abs(u_az_user) < 1e-6
    G_az_norm = 1.0;
else
    G_az_norm = (sin(u_az_user) / u_az_user)^2;
end
G_az_norm_dB = 10*log10(G_az_norm);
G_az_absolute = Gdash * G_az_norm;
G_az_absolute_dB = 10*log10(G_az_absolute);

% ---- ELEVATION GAIN ----
u_el_user = pi * De * sind(el_angle_input);
if abs(u_el_user) < 1e-6
    G_el_norm = 1.0;
else
    G_el_norm = (sin(u_el_user) / u_el_user)^2;
end
G_el_norm_dB = 10*log10(G_el_norm);
G_el_absolute = Gdash * G_el_norm;
G_el_absolute_dB = 10*log10(G_el_absolute);

% ---- TOTAL GAIN ----
G_total = Gdash * G_az_norm * G_el_norm;
G_total_dB = 10*log10(G_total);

% For monostatic radar
GtGr_user = (G_az_absolute * G_el_absolute);
GtGr_user_dB = 10*log10(GtGr_user);

% ---- PROPAGATION FACTOR ----
dd_user = sqrt(R_actual^2 + (ht - hr)^2);
di_user = sqrt(R_actual^2 + (ht + hr)^2);

Ed_user = (1/dd_user) * exp(-1j*k0*dd_user);
Ei_user = reflection * (1/di_user) * exp(-1j*k0*di_user);

F_amp_user = abs(Ed_user + Ei_user) / abs(Ed_user);
Fpow4_user = F_amp_user^4;
Fpow4_user_dB = 10*log10(Fpow4_user);

% ---- RECEIVED POWER ----
Pr_fs_user = (Pt * GtGr_user * lambda^2 * sigma) / ((4*pi)^3 * R_actual^4);
Pr_user = Pr_fs_user * Fpow4_user;
Pr_user_dB = 10*log10(Pr_user + eps);
Pr_fs_user_dB = 10*log10(Pr_fs_user + eps);

SNR_user = Pr_user_dB - Pn_dB;

%% ============================================================
%% PART 8: DISPLAY RESULTS
%% ============================================================

fprintf('\n');
fprintf('════════════════════════════════════════════════════════\n');
fprintf('               CALCULATION RESULTS\n');
fprintf('════════════════════════════════════════════════════════\n\n');

fprintf('─── QUERY PARAMETERS ───────────────────────────────────\n');
fprintf('Range:                %.2f m\n', R_actual);
fprintf('Azimuth offset:       %.2f° from boresight\n', az_angle_input);
fprintf('Elevation angle:      %.2f°\n', el_angle_input);
fprintf('\n');

fprintf('─── AZIMUTH GAIN ───────────────────────────────────────\n');
fprintf('Normalized gain:      %.6f (%.2f dB)\n', G_az_norm, G_az_norm_dB);
fprintf('Absolute gain:        %.2f (%.2f dB)\n', G_az_absolute, G_az_absolute_dB);
fprintf('\n');

fprintf('─── ELEVATION GAIN ─────────────────────────────────────\n');
fprintf('Normalized gain:      %.6f (%.2f dB)\n', G_el_norm, G_el_norm_dB);
fprintf('Absolute gain:        %.2f (%.2f dB)\n', G_el_absolute, G_el_absolute_dB);
fprintf('\n');

fprintf('─── COMBINED ANTENNA GAIN ──────────────────────────────\n');
fprintf('G_total (one-way):    %.2f (%.2f dB)\n', G_total, G_total_dB);
fprintf('Gt × Gr (monostatic): %.2e (%.2f dB)\n', GtGr_user, GtGr_user_dB);
fprintf('\n');

fprintf('─── TWO-RAY PROPAGATION FACTOR ─────────────────────────\n');
fprintf('Direct path (dd):     %.2f m\n', dd_user);
fprintf('Reflected path (di):  %.2f m\n', di_user);
fprintf('Path difference:      %.2f m\n', di_user - dd_user);
fprintf('Field amplitude (F):  %.4f\n', F_amp_user);
fprintf('Power factor (F⁴):    %.4f (%.2f dB)\n', Fpow4_user, Fpow4_user_dB);
fprintf('\n');

fprintf('─── RECEIVED POWER ─────────────────────────────────────\n');
fprintf('Transmit power (Pt):  %.2f dBW (%.0f W)\n', 10*log10(Pt), Pt);
fprintf('Free-space Pr:        %.2f dBW\n', Pr_fs_user_dB);
fprintf('Two-ray Pr (with F⁴): %.2f dBW\n', Pr_user_dB);
fprintf('Multipath effect:     %.2f dB\n', Pr_user_dB - Pr_fs_user_dB);
fprintf('\n');

fprintf('─── SIGNAL-TO-NOISE RATIO ──────────────────────────────\n');
fprintf('Noise floor (Pn):     %.2f dBW\n', Pn_dB);
fprintf('SNR:                  %.2f dB\n', SNR_user);

if SNR_user > 20
    fprintf('Detection quality:    EXCELLENT (SNR > 20 dB)\n');
elseif SNR_user > 10
    fprintf('Detection quality:    GOOD (10 < SNR < 20 dB)\n');
elseif SNR_user > 0
    fprintf('Detection quality:    MARGINAL (0 < SNR < 10 dB)\n');
else
    fprintf('Detection quality:    BELOW NOISE (SNR < 0 dB)\n');
end

fprintf('════════════════════════════════════════════════════════\n');