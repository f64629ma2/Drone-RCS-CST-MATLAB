clear; clc; close all;

hr = 150;                      % radar height (m)
xt = 1000;                     % target X position (m) - East(+) / West(-)
yt = 1000;                     % target Y position (m) - North(+) / South(-)
zt = 250;                      % target height (m)
sigma = 10;                  % target radar cross-section (m²)
Pt = 25e3;                     % transmit power (W)
f = 9e9;                       % frequency (Hz) - X-band radar
c = 3e8;                       % speed of light (m/s)
lambda = c/f;                  % wavelength (m) = 0.0333 m
k0 = 2*pi/lambda;              % wave number
Gdash = 1000;                  % boresight power gain (linear) ~ 30 dB
D_az = 4.0;                    % azimuth aperture (m)
                               % Larger D_az → narrower beam → shorter arc
                               % Try: 1.0, 2.0, 4.0, 8.0
D_el = 0.3;                    % elevation aperture (m)
Da = D_az/lambda;              % normalized azimuth aperture
De = D_el/lambda;              % normalized elevation aperture
Gamma = -0.7;                  % ground reflection coefficient (negative for phase flip)
% ---- Noise Floor ----
tau = 120e-9;                  % pulse width (s)
B = 1/tau;                     % bandwidth (Hz) ≈ 8.33 MHz
kB = 1.38e-23;                 % Boltzmann constant (J/K)
T = 290;                       % system noise temperature (K)
Pn = kB * T * B;               % noise power (W)
Pn_dB = 10*log10(Pn);          % noise floor (dBW)
% Planar (ground) range to target
R_planar_target = sqrt(xt^2 + yt^2);

% Target azimuth angle (clockwise from North)
theta_target = atan2d(xt, yt);
if theta_target < 0
    theta_target = theta_target + 360;  % convert to [0, 360]
end
R_slant_target = sqrt(xt^2 + yt^2 + (zt - hr)^2);

% Elevation angle from radar to target
elevation_target = atand((zt - hr) / R_planar_target);
% Determine quadrant for verification
if xt >= 0 && yt >= 0
    quadrant = 'NE (1st quadrant)';
    quadrant_check = 'X>0, Y>0';
elseif xt < 0 && yt >= 0
    quadrant = 'NW (2nd quadrant)';
    quadrant_check = 'X<0, Y>0';
elseif xt < 0 && yt < 0
    quadrant = 'SW (3rd quadrant)';
    quadrant_check = 'X<0, Y<0';
else
    quadrant = 'SE (4th quadrant)';
    quadrant_check = 'X>0, Y<0';
end
fprintf('       TARGET INFORMATION\n');
fprintf('Position:          (%.0f, %.0f, %.0f) m\n', xt, yt, zt);
fprintf('Planar range:      %.1f m\n', R_planar_target);
fprintf('Slant range:       %.1f m\n', R_slant_target);
fprintf('Azimuth angle:     %.2f° (CW from North)\n', theta_target);
fprintf('Elevation angle:   %.2f°\n', elevation_target);


beamwidth_3dB = 51 * (lambda / D_az);  % degrees

arc_angular_width = 2 * beamwidth_3dB;
fprintf('Azimuth aperture:  %.2f m\n', D_az);
fprintf('Wavelength:        %.4f m\n', lambda);
fprintf('3dB Beamwidth:     %.4f°\n', beamwidth_3dB);
fprintf('Expected arc width: ~%.4f° (≈2×beamwidth)\n', arc_angular_width);
fprintf('\n');
fprintf('Arc will span approximately from %.2f° to %.2f°\n', ...
        theta_target - beamwidth_3dB, theta_target + beamwidth_3dB);

% The elevation pattern depends on the vertical angle to target
u_el = pi * De * sind(elevation_target);
if abs(u_el) < 1e-6
    G_el = 1.0;  % At boresight, sinc²(0) = 1
else
    G_el = (sin(u_el) / u_el)^2;
end

fprintf('Elevation gain: G_el = %.4f (%.2f dB)\n', G_el, 10*log10(G_el));

% Direct path distance
dd_target = sqrt(R_planar_target^2 + (zt - hr)^2);

% Reflected path distance (uses mirror image below ground)
di_target = sqrt(R_planar_target^2 + (zt + hr)^2);

% Electric field phasors (complex exponentials)
Ed_target = (1/dd_target) * exp(-1j * k0 * dd_target);
Ei_target = Gamma * (1/di_target) * exp(-1j * k0 * di_target);

% Total field amplitude (vector sum)
F_amp_target = abs(Ed_target + Ei_target) / abs(Ed_target);

% Two-way power factor (F⁴ for monostatic radar)
Fpow4_target = F_amp_target^4;

fprintf('Two-ray factor: F⁴ = %.4f (%.2f dB)\n\n', ...
        Fpow4_target, 10*log10(Fpow4_target));



Rmax = 2000;                   % maximum display range (m)
Nr = 400;                      % number of range bins
Nth = 1440;                    % number of angle bins (0.25° steps)

R_vec = linspace(0, Rmax, Nr);           % range bins (m)
RA_vec = linspace(0, 360, Nth);          % rotation angles (deg, CW from North)

% Create 2D meshgrid for polar coordinates
[RA_grid, R_grid] = meshgrid(RA_vec, R_vec);

% Initialize all points with noise floor
Pr_polar_dB = Pn_dB * ones(size(R_grid));

fprintf('========================================\n');
fprintf('   SIMULATING 360° ANTENNA ROTATION\n');
fprintf('========================================\n');
fprintf('Rotation | Offset from | Azimuth  | Received\n');
fprintf('Angle    | Target      | Gain     | Power\n');
fprintf('(deg)    | (deg)       |          | (dBW)\n');
fprintf('------------------------------------------------\n');

for j = 1:Nth
    RA_current = RA_vec(j);    % current antenna pointing direction
    
    % ---- Calculate Angular Offset from Target ----
    % How far is the antenna pointing from the target bearing?
    delta_az = RA_current - theta_target;
    
    delta_az = mod(delta_az + 180, 360) - 180;
    

    if abs(delta_az) > 90
        continue;  % Skip back hemisphere
    end
    
    % ---- Calculate Azimuth Gain Pattern ----
    % The antenna gain follows a sinc² pattern:
    % g(θ) = [sin(u)/u]² where u = π(D/λ)sin(θ)
    u_az = pi * Da * sind(delta_az);
    
    if abs(u_az) < 1e-6
        G_az = 1.0;  % Maximum gain at boresight (delta_az = 0)
    else
        G_az = (sin(u_az) / u_az)^2;  % sinc² pattern
    end
    
    % Only process if gain is above negligible threshold
    if G_az > 1e-12
        
        % ---- Calculate Total Antenna Gain ----
        G_total = Gdash * G_az * G_el;
        
        % ---- Radar Equation ----
        % Pr = (Pt × G² × λ² × σ × F⁴) / ((4π)³ × R⁴)
        Pr_target = (Pt * G_total^2 * lambda^2 * sigma * Fpow4_target) / ...
                    ((4*pi)^3 * R_slant_target^4);
        
        % Convert to dB
        Pr_dB = 10*log10(Pr_target + eps);
        
        % Clip to noise floor (can't receive less than noise)
        Pr_dB = max(Pr_dB, Pn_dB);
        
   
        [~, idx_range] = min(abs(R_vec - R_planar_target));
        range_width = 3;  % span 3 range bins
        r_indices = max(1, idx_range-range_width) : min(Nr, idx_range+range_width);
        
        % Store received power at (RA, R) location
        Pr_polar_dB(r_indices, j) = Pr_dB;
        
        % ---- Print Progress at Key Angles ----
        if abs(delta_az) <= 1.5 || mod(RA_current, 45) < 0.3
            fprintf('%7.2f  | %+8.2f    | %8.6f | %10.2f\n', ...
                    RA_current, delta_az, G_az, Pr_dB);
        end
    end
end

fprintf('------------------------------------------------\n');
fprintf('Rotation complete!\n');
fprintf('========================================\n\n');
RA_rad = deg2rad(RA_grid);
X = R_grid .* sin(RA_rad);     % East coordinate
Y = R_grid .* cos(RA_rad);     % North coordinate

% ---- Verify Coordinate Conversion ----
X_check = R_planar_target * sind(theta_target);
Y_check = R_planar_target * cosd(theta_target);
error_distance = sqrt((X_check - xt)^2 + (Y_check - yt)^2);

fprintf('========================================\n');
fprintf('    COORDINATE CONVERSION CHECK\n');
fprintf('========================================\n');
fprintf('Target position (input):\n');
fprintf('  X = %10.2f m, Y = %10.2f m\n', xt, yt);
fprintf('\n');
fprintf('Target from polar (RA=%.2f°, R=%.2f m):\n', theta_target, R_planar_target);
fprintf('  X = %10.2f m, Y = %10.2f m\n', X_check, Y_check);
fprintf('\n');
fprintf('Conversion error: %.4f m', error_distance);
if error_distance < 0.1
    fprintf(' ✓ EXCELLENT\n');
elseif error_distance < 1
    fprintf(' ✓ Good\n');
else
    fprintf(' ✗ ERROR - Check conversion!\n');
end
fprintf('========================================\n\n');

figure('Color', 'k', 'Position', [100 100 1200 950]);

figure('Color', 'w', 'Position', [100 100 1200 950]);

% ---- Plot Surface ----
surf(X/1000, Y/1000, zeros(size(X)), Pr_polar_dB, ...
     'EdgeColor', 'none', 'FaceColor', 'interp');
view(2);  % Top-down view (like a real radar display)
hold on;

% ---- Formatting ----
axis equal;
colormap(jet(256));
caxis([Pn_dB - 3, max(Pr_polar_dB(:))]);

% Colorbar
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
set(gca, 'GridColor', 'k', 'GridAlpha', 0.15, 'LineWidth', 0.5);

% ---- Add Coordinate Axes (Crosshairs) ----
plot3([-Rmax Rmax]/1000, [0 0], [1 1], 'w-', 'LineWidth', 1.5);
plot3([0 0], [-Rmax Rmax]/1000, [1 1], 'w-', 'LineWidth', 1.5);

% ---- Mark Radar Position ----
plot3(0, 0, 2, 'ko', 'MarkerSize', 16, 'MarkerFaceColor', 'w', 'LineWidth', 2);
text(0.12, -0.15, 2, 'RADAR', 'Color', 'w', 'FontSize', 11, ...
     'FontWeight', 'bold', 'BackgroundColor', 'k');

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

% Set axis limits
xlim([-Rmax Rmax]/1000);
ylim([-Rmax Rmax]/1000);

text(xt/1000 + 0.08, yt/1000 + 0.08, 2, 'T1', 'Color', 'w', ...
     'FontSize', 11, 'FontWeight', 'bold', 'BackgroundColor', 'k');

%% ============================================================
%% PART 9: :Printing Results
%% ============================================================

% Find peak received power
[max_Pr, idx_max] = max(Pr_polar_dB(:));
[row_max, col_max] = ind2sub(size(Pr_polar_dB), idx_max);
RA_detected = RA_vec(col_max);
R_detected = R_vec(row_max);

% Calculate SNR
SNR_peak = max_Pr - Pn_dB;

% Detection errors
bearing_error = abs(RA_detected - theta_target);
range_error = abs(R_detected - R_planar_target);

fprintf('========================================\n');
fprintf('        DETECTION SUMMARY\n');
fprintf('========================================\n');
fprintf('Noise floor:         %.2f dBW\n', Pn_dB);
fprintf('Maximum received:    %.2f dBW\n', max_Pr);
fprintf('Peak SNR:            %.2f dB\n', SNR_peak);
fprintf('\n');
fprintf('DETECTED POSITION:\n');
fprintf('  Bearing (RA):      %.2f°\n', RA_detected);
fprintf('  Range (R):         %.0f m\n', R_detected);
fprintf('\n');
fprintf('TRUE TARGET POSITION:\n');
fprintf('  Bearing (RA):      %.2f°\n', theta_target);
fprintf('  Range (R):         %.0f m\n', R_planar_target);
fprintf('\n');
fprintf('DETECTION ACCURACY:\n');
fprintf('  Bearing error:     %.3f°\n', bearing_error);
fprintf('  Range error:       %.0f m\n', range_error);
fprintf('========================================\n\n');

fprintf('========================================\n');
fprintf('   EXPERIMENT SUGGESTIONS\n');
fprintf('========================================\n');
fprintf('Try changing these parameters:\n');
fprintf('\n');
fprintf('1. TARGET POSITION (lines 20-22):\n');
fprintf('   xt = -1000, yt = 1000  → NW quadrant\n');
fprintf('   xt = 1000,  yt = -1000 → SE quadrant\n');
fprintf('   xt = 0,     yt = 1500  → Due North\n');
fprintf('\n');
fprintf('2. ANTENNA APERTURE (line 39):\n');
fprintf('   D_az = 1.0  → Wide beam (%.3f°), long arc\n', 51*lambda/1.0);
fprintf('   D_az = 2.0  → Medium beam (%.3f°)\n', 51*lambda/2.0);
fprintf('   D_az = 8.0  → Narrow beam (%.3f°), short arc\n', 51*lambda/8.0);
fprintf('\n');
fprintf('3. TARGET HEIGHT (line 22):\n');
fprintf('   zt = 100   → Low target\n');
fprintf('   zt = 1000  → High target (affects multipath)\n');


fprintf('\n========================================\n');
fprintf('  AZIMUTH GAIN AROUND TARGET\n');
fprintf('========================================\n');
fprintf('Target bearing: %.2f°\n\n', theta_target);
fprintf('RA (deg) | Offset (deg) | G_az      | G_az (dB)\n');
fprintf('----------------------------------------------\n');

% Print gain for angles around the target (±2°)
for test_angle = theta_target-2 : 0.5 : theta_target+2
    delta_test = test_angle - theta_target;
    delta_test = mod(delta_test + 180, 360) - 180;
    
    u_test = pi * Da * sind(delta_test);
    if abs(u_test) < 1e-6
        G_test = 1.0;
    else
        G_test = (sin(u_test) / u_test)^2;
    end
    
    fprintf('%7.2f  | %+9.2f    | %.6f | %+7.2f\n', ...
            test_angle, delta_test, G_test, 10*log10(G_test));
end

fprintf('----------------------------------------------\n');
fprintf('Maximum gain (G_az = 1.0) occurs at %.2f°\n', theta_target);
fprintf('3dB points at %.2f° and %.2f°\n', ...
        theta_target - beamwidth_3dB/2, theta_target + beamwidth_3dB/2);
fprintf('========================================\n\n');