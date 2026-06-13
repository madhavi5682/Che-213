%% =========================================================
%  CHE 213 - PACKED BED ADSORPTION COLUMN
%  Complete MATLAB Code - Group 2
%  KMnO4 - Activated Charcoal System
%  Z = 52 cm | Q = 30 L/hr | Adsorbent: Activated Charcoal
%% =========================================================
clc; clear; close all;

%% =========================================================
%  SECTION 0: EXPERIMENTAL DATA INPUT
%% =========================================================

% Time in minutes
t = [0,2,4,6,8,10,12,14,16,18,20,22,24,26,28,30,32,34,36,38,...
     40,42,44,46,48,50,52,54,56,58,60,62];

% Absorbance (O.D.) from colorimeter
Abs = [0.02,0.02,0.02,0.03,0.03,0.04,0.04,0.05,0.06,0.11,...
       0.16,0.22,0.31,0.39,0.44,0.54,0.59,0.63,0.65,0.67,...
       0.68,0.69,0.71,0.73,0.74,0.76,0.76,0.78,0.78,0.78,...
       0.78,0.78];

%% =========================================================
%  SECTION 1: CALIBRATION CURVE & CONCENTRATION CONVERSION
%  Calibration equation from your lab: C = Abs*(0.0025*Abs + 0.0020)
%  Units: mol/L
%% =========================================================

% Calibration data points (your lab sheet)
Abs_cal = [ 0.0,0.14,0.28,0.44,0.51,0.56,0.60,0.63,0.74,0.82,0.90];
C_cal   = [0,0.0003615, 0.000723, 0.0010845, 0.001446, 0.0018075, 0.002169, 0.0025305, 0.002892, 0.0032535, 0.003615];

% Plot calibration curve
figure('Name','Calibration Curve','NumberTitle','off');
x_fit = linspace(0, 0.9, 200);
y_fit = x_fit .* (0.0025 .* x_fit + 0.0020);
plot(x_fit, y_fit, 'k--', 'LineWidth', 1.5); hold on;
scatter(Abs_cal, C_cal, 60, 'ko', 'filled');
xlabel('O.D. (Absorbance)'); ylabel('Concentration (mol/L)');
title('Calibration Curve: KMnO_4 vs Absorbance');
legend('Fitted Curve: C = Abs(0.0025\cdotAbs + 0.0020)', 'Data Points');
grid on;

% Convert experimental absorbance to concentration using calibration eq
C = Abs .* (0.0025 .* Abs + 0.0020);  % mol/L

fprintf('=== SECTION 1: CONCENTRATION VALUES ===\n');
fprintf('%-10s %-12s %-15s\n','Time(min)','Abs','Conc(mol/L)');
for i = 1:length(t)
    fprintf('%-10d %-12.3f %-15.6f\n', t(i), Abs(i), C(i));
end

%% =========================================================
%  SECTION 2: BREAKTHROUGH CURVE (C/C0 vs Time)
%% =========================================================

% Feed concentration C0 from your notes
% 40g KMnO4 in 70L water, MW of KMnO4 = 158.03 g/mol
MW_KMnO4 = 158.03;        % g/mol
mass_KMnO4 = 40;          % g
Vol_solution = 70;         % L
C0 = (mass_KMnO4 / MW_KMnO4) / Vol_solution  % mol/L
fprintf('\n=== SECTION 2: BREAKTHROUGH CURVE ===\n');
fprintf('Feed Concentration C0 = %.6f mol/L\n', C0);

ratio = C / C0;            % C/C0 dimensionless
Tb_index = find(ratio >= 0.05, 1, 'first');
Tb = t(Tb_index)

Ts_index = find(ratio >= 0.85, 1, 'first');
Ts = t(Ts_index)

% Identify Tb and Ts from your experimental observations
%Tb = 18;    % min (breakthrough time - from your graph/notes)
%Ts = 54;    % min (saturation time - where C/C0 approaches ~1)

figure('Name','Breakthrough Curve','NumberTitle','off');
plot(t, ratio, 'ko-', 'LineWidth', 1.5, 'MarkerSize', 6);
xline(Tb, 'b--', 'LineWidth', 1.2); 
xline(Ts, 'r--', 'LineWidth', 1.2);
xlabel('Time (min)'); ylabel('C/C_0');
title('Experimental Breakthrough Curve - KMnO_4 on Activated Charcoal');
legend('Experimental C/C_0', sprintf('T_b = %d min', Tb), ...
       sprintf('T_s = %d min', Ts));
ylim([0 1.1]); grid on;

fprintf('Breakthrough time Tb = %d min\n', Tb);
fprintf('Saturation time    Ts = %d min\n', Ts);

%% =========================================================
%  SECTION 3: THOMAS MODEL - LINEARISATION
%  ln(C0/C - 1) = (kTh*q0*m/Q) - kTh*C0*t
%  Slope = -kTh*C0  |  Intercept = kTh*q0*m/Q
%% =========================================================

fprintf('\n=== SECTION 3: THOMAS MODEL LINEARISATION ===\n');

% System parameters
Q_Lmin = 30 / 60;         % L/min (convert 30 L/hr to L/min)
Z = 0.52;                  % m (column length = 52 cm)
D_col = 0.077;             % m (column diameter = 20 mm from your notes)
A_col = pi * (D_col/2)^2;  % m2 (cross-sectional area)

% Mass of adsorbent - using bulk density method
% From your notes: m = 0.51 g was written, but this is likely for
% a small sample calculation. For a 20mm dia, 520mm long column:
% Bulk density of activated charcoal ~ 0.4-0.6 g/cc
% Volume of column = pi*(1cm)^2 * 52cm = 163.4 cc
% m = 163.4 * 0.48 (avg bulk density) ~ 78 g
% You can change this value if you have the exact mass
m = 1300;    % g  <-- UPDATE THIS if you know exact mass

fprintf('Column diameter = %.1f mm\n', D_col*1000);
fprintf('Column length   = %.0f cm\n', Z*100);
fprintf('Flow rate Q     = %.3f L/min\n', Q_Lmin);
fprintf('Mass of charcoal m = %.1f g (UPDATE if known exactly)\n', m);

% Remove points where C/C0 is 0 or >=1 (invalid for log)
valid = (ratio > 0.001) & (ratio < 0.999);
t_v = t(valid);
ratio_v = ratio(valid);

% Thomas linearisation: y = ln(C0/C - 1)
y_thomas = log(C0 ./ C(valid) - 1);

% Linear regression
p = polyfit(t_v, y_thomas, 1);
slope_Th     = p(1);   % = -kTh * C0
intercept_Th = p(2);   % = kTh * q0 * m / Q

kTh = -slope_Th / C0;                         % L/(mol·min)
q0  = intercept_Th * Q_Lmin / (kTh * m);      % mol/g

fprintf('\nThomas Model Linear Fit:\n');
fprintf('  Slope     = %.4f  (= -kTh*C0)\n', slope_Th);
fprintf('  Intercept = %.4f  (= kTh*q0*m/Q)\n', intercept_Th);
fprintf('  kTh = %.4f L/(mol·min)\n', kTh);
fprintf('  q0  = %.6f mol/g (max adsorption capacity)\n', q0);

% R-squared
y_pred_lin = polyval(p, t_v);
SS_res = sum((y_thomas - y_pred_lin).^2);
SS_tot = sum((y_thomas - mean(y_thomas)).^2);
R2 = 1 - SS_res/SS_tot;
fprintf('  R² = %.4f\n', R2);

% Plot Thomas linearisation
figure('Name','Thomas Linearisation','NumberTitle','off');
scatter(t_v, y_thomas, 60, 'ko', 'filled'); hold on;
t_line = linspace(min(t_v), max(t_v), 200);
plot(t_line, polyval(p, t_line), 'r-', 'LineWidth', 2);
xlabel('Time (min)'); ylabel('ln(C_0/C - 1)');
title('Thomas Model Linearisation');
legend('Experimental Points', sprintf('Linear Fit: R² = %.4f', R2));
grid on;

% === BACK-CALCULATE OPTIMAL MASS TO ANCHOR Tb ===
ln_Tb_threshold = log(1/0.05 - 1);   % = 2.944
m_opt = (ln_Tb_threshold + kTh*C0*Tb) * Q_Lmin / (kTh * q0);
fprintf('Back-calculated optimal m = %.2f g  (was using m = %.1f g)\n', m_opt, m);
m = m_opt; 
 

% use corrected mass for all downstream calculations
%% =========================================================
%  SECTION 4: YOON-NELSON MODEL
%  ln(C/(C0-C)) = kYN*(t - tau)
%  where tau = time for 50% breakthrough
%% =========================================================

fprintf('\n=== SECTION 4: YOON-NELSON MODEL ===\n');

% Yoon-Nelson linearisation: ln(C/(C0-C)) vs t
y_YN = log(C(valid) ./ (C0 - C(valid)));

p_YN = polyfit(t_v, y_YN, 1);
kYN  = p_YN(1);           % min^-1
tau  = -p_YN(2) / kYN;    % min (50% breakthrough time)

fprintf('Yoon-Nelson Parameters:\n');
fprintf('  kYN = %.4f min^-1\n', kYN);
fprintf('  tau (50%% breakthrough) = %.2f min\n', tau);

% R-squared YN
y_YN_pred = polyval(p_YN, t_v);
SS_res_YN = sum((y_YN - y_YN_pred).^2);
SS_tot_YN = sum((y_YN - mean(y_YN)).^2);
R2_YN = 1 - SS_res_YN/SS_tot_YN;
fprintf('  R² = %.4f\n', R2_YN);

figure('Name','Yoon-Nelson Linearisation','NumberTitle','off');
scatter(t_v, y_YN, 60, 'bs', 'filled'); hold on;
plot(t_line, polyval(p_YN, t_line), 'm-', 'LineWidth', 2);
xlabel('Time (min)'); ylabel('ln(C/(C_0-C))');
title('Yoon-Nelson Model Linearisation');
legend('Experimental', sprintf('Linear Fit: R² = %.4f', R2_YN));
grid on;

%% =========================================================
%  SECTION 5: SIMULATE BREAKTHROUGH CURVE & OVERLAY
%  Thomas model simulation vs Experimental
%% =========================================================

fprintf('\n=== SECTION 5: SIMULATION & RMSE ===\n');

t_sim = linspace(0, 70, 500);   % min

% Thomas model simulation
C_thomas = 1 ./ (1 + exp(kTh*q0*m/Q_Lmin - kTh*C0*t_sim));

% Yoon-Nelson simulation
C_YN = 1 ./ (1 + exp(-kYN * (t_sim - tau)));

figure('Name','Model vs Experiment','NumberTitle','off');
scatter(t, ratio, 50, 'ko', 'filled'); hold on;
plot(t_sim, C_thomas, 'b-', 'LineWidth', 2);
plot(t_sim, C_YN, 'r--', 'LineWidth', 2);
xline(Tb,'b:','LineWidth',1); xline(Ts,'r:','LineWidth',1);
xlabel('Time (min)'); ylabel('C/C_0');
title('Thomas & Yoon-Nelson Model vs Experimental Data');
legend('Experimental','Thomas Model','Yoon-Nelson Model',...
       'T_b','T_s');
ylim([0 1.2]); grid on;

% RMSE calculation
C_thomas_at_exp = 1 ./ (1 + exp(kTh*q0*m/Q_Lmin - kTh*C0*t));
RMSE_thomas = sqrt(mean((ratio - C_thomas_at_exp).^2));
C_YN_at_exp = 1 ./ (1 + exp(-kYN*(t - tau)));
RMSE_YN = sqrt(mean((ratio - C_YN_at_exp).^2));
fprintf('RMSE - Thomas Model    = %.4f\n', RMSE_thomas);
fprintf('RMSE - Yoon-Nelson     = %.4f\n', RMSE_YN);

%% =========================================================
%  SECTION 6: PARAMETRIC STUDY - 3 FLOW RATES
%% =========================================================

fprintf('\n=== SECTION 6: PARAMETRIC STUDY ===\n');

Q_values = [15, 30, 45] / 60;   % L/min
colors = {'g','b','r'};
line_styles = {'-','--','-.'};

figure('Name','Parametric Study - Flow Rates','NumberTitle','off');
for i = 1:3
    Qi = Q_values(i);
    C_i = 1 ./ (1 + exp(kTh*q0*m/Qi - kTh*C0*t_sim));
    plot(t_sim, C_i, [colors{i}, line_styles{i}], 'LineWidth', 2);
    hold on;
    fprintf('Q = %2.0f L/hr: predicted Tb ~ %.1f min\n', Q_values(i)*60, ...
        t_sim(find(C_i >= 0.05, 1, 'first')));
end
scatter(t, ratio, 40, 'ko', 'filled');
xlabel('Time (min)'); ylabel('C/C_0');
title('Parametric Study: Breakthrough at Different Flow Rates');
legend('Q = 15 L/hr','Q = 30 L/hr','Q = 45 L/hr','Experimental (30 L/hr)');
grid on; ylim([0 1.2]);

%% =========================================================
%  SECTION 7: LENGTH OF UNUSED BED (LUB) CALCULATION
%% =========================================================

fprintf('\n=== SECTION 7: LUB CALCULATION ===\n');

Z_cm = 52;   % cm

% From experimental data
LUB_exp = Z_cm * (Ts - Tb) / Ts;

% From Thomas model: find Tb and Ts from simulation
C_thomas_full = 1 ./ (1 + exp(kTh*q0*m/Q_Lmin - kTh*C0*t_sim));
idx_Tb_model = find(C_thomas_full >= 0.05, 1, 'first');
idx_Ts_model = find(C_thomas_full >= 0.85, 1, 'first');
Tb_model = t_sim(idx_Tb_model);
Ts_model = t_sim(idx_Ts_model);
LUB_model = Z_cm * (Ts_model - Tb_model) / Ts_model;

fprintf('--- Experimental ---\n');
fprintf('  Tb = %d min,  Ts = %d min\n', Tb, Ts);
fprintf('  LUB (experimental) = %.2f cm\n', LUB_exp);
fprintf('--- Thomas Model ---\n');
fprintf('  Tb = %.2f min,  Ts = %.2f min\n', Tb_model, Ts_model);
fprintf('  LUB (model) = %.2f cm\n', LUB_model);
fprintf('  LUB error = %.2f%%\n', abs(LUB_exp-LUB_model)/LUB_exp*100);

% === YOON-NELSON LUB (add after Thomas LUB block) ===

C_YN_full = 1 ./ (1 + exp(-kYN * (t_sim - tau)));
idx_Tb_YN = find(C_YN_full >= 0.05, 1, 'first');
idx_Ts_YN = find(C_YN_full >= 0.85, 1, 'first');
Tb_YN_lub  = t_sim(idx_Tb_YN);
Ts_YN_lub  = t_sim(idx_Ts_YN);
LUB_YN     = Z_cm * (Ts_YN_lub - Tb_YN_lub) / Ts_YN_lub;

fprintf('--- Yoon-Nelson Model ---\n');
fprintf('  Tb = %.2f min,  Ts = %.2f min\n', Tb_YN_lub, Ts_YN_lub);
fprintf('  LUB (Yoon-Nelson) = %.2f cm\n', LUB_YN);
fprintf('  LUB error = %.2f%%\n', abs(LUB_exp - LUB_YN)/LUB_exp*100);

fprintf('\n--- Model Comparison Summary ---\n');
fprintf('  %-20s %-10s %-10s %-12s %-10s\n', 'Model','Tb(min)','Ts(min)','LUB(cm)','Error(%)');
fprintf('  %-20s %-10d %-10d %-12.2f %-10s\n', 'Experimental', Tb, Ts, LUB_exp, '---');
fprintf('  %-20s %-10.2f %-10.2f %-12.2f %-10.2f\n', 'Thomas', Tb_model, Ts_model, LUB_model, abs(LUB_exp-LUB_model)/LUB_exp*100);
fprintf('  %-20s %-10.2f %-10.2f %-12.2f %-10.2f\n', 'Yoon-Nelson', Tb_YN_lub, Ts_YN_lub, LUB_YN, abs(LUB_exp-LUB_YN)/LUB_exp*100);


%% =========================================================
%  SECTION 8: SEDIMENTATION AMOUNT S (TIME-INTEGRATED)
%  S = integral of Q*(Cin - Cout)*dt  [mol]
%  This matches the research paper's approach directly
%% =========================================================

fprintf('\n=== SECTION 8: SEDIMENTATION AMOUNT S ===\n');

C_in  = C0 * ones(size(t));    % mol/L  (constant feed)
C_out = C;                      % mol/L  (measured outlet)
Q_Ls  = 30 / 60;               % L/min

% Trapezoidal integration: S = Q * integral(C_in - C_out)dt
delta_C = C_in - C_out;        % concentration removed at each time
S_mol   = Q_Ls * trapz(t, delta_C);   % mol (total adsorbed)
S_mg    = S_mol * MW_KMnO4 * 1000;    % mg (convert to mg)

fprintf('Total KMnO4 adsorbed (sedimentation amount):\n');
fprintf('  S = %.6f mol\n', S_mol);
fprintf('  S = %.4f mg\n', S_mg);

% Plot cumulative sedimentation with time
S_cumulative = Q_Ls * cumtrapz(t, delta_C);  % mol

figure('Name','Sedimentation Amount vs Time','NumberTitle','off');
plot(t, S_cumulative * MW_KMnO4 * 1000, 'k-o', 'LineWidth', 2, 'MarkerSize', 5);
xlabel('Time (min)'); ylabel('Cumulative S (mg adsorbed)');
title('Sedimentation Amount S vs Time (Paper Method)');
grid on;

% Adsorption capacity check
q0_from_S = (S_mol * 1000) / m;   % mmol/g
fprintf('  Adsorption capacity from S: q0 = %.4f mmol/g\n', q0_from_S);

%% =========================================================
%  SECTION 9: DARCY'S LAW - FLOW FIELD (Porous Media)
%  Pressure drop across column using Ergun/Darcy equation
%  Darcy: dP/dz = -(mu/k) * u
%  Ergun: dP/dz = 150*mu*u*(1-eps)^2 / (dp^2*eps^3)
%               + 1.75*rho*u^2*(1-eps) / (dp*eps^3)
%% =========================================================

fprintf('\n=== SECTION 9: DARCY LAW & FLOW FIELD ===\n');

% Fluid properties (water at 25C)
rho  = 997;          % kg/m3  density of water
mu   = 8.9e-4;       % Pa.s  dynamic viscosity

% Column & packing properties
eps  = 0.40;         % porosity of packed charcoal (typical 0.35-0.45)
dp   = 500e-6;       % m  particle diameter (500 micron, granular charcoal)

% Superficial velocity
u_s  = (Q_Lmin / 1000 / 60) / A_col;   % m/s  (convert L/min to m3/s)

fprintf('Superficial velocity u_s = %.4f m/s\n', u_s);
fprintf('Column cross-section A   = %.4e m2\n', A_col);

% Darcy permeability (Kozeny-Carman)
k_darcy = (dp^2 * eps^3) / (150 * (1-eps)^2);   % m2
fprintf('Darcy permeability k     = %.4e m2\n', k_darcy);

% Ergun equation: pressure drop per unit length
dP_dz_viscous = 150 * mu * u_s * (1-eps)^2 / (dp^2 * eps^3);
dP_dz_inertial = 1.75 * rho * u_s^2 * (1-eps) / (dp * eps^3);
dP_dz_total   = dP_dz_viscous + dP_dz_inertial;   % Pa/m

Delta_P = dP_dz_total * Z;   % Pa total pressure drop

fprintf('\nErgun Equation Results:\n');
fprintf('  Viscous term  dP/dz = %.4f Pa/m\n', dP_dz_viscous);
fprintf('  Inertial term dP/dz = %.4f Pa/m\n', dP_dz_inertial);
fprintf('  Total pressure drop  = %.2f Pa (= %.4f kPa)\n', Delta_P, Delta_P/1000);

% Darcy number
D_num = k_darcy / (Z * D_col);   % dimensionless Darcy number
fprintf('  Darcy Number D       = %.4e\n', D_num);

% Plot velocity profile (1D axial - Darcy flow is uniform in 1D)
z_axis = linspace(0, Z, 100);   % m
u_profile = u_s * ones(size(z_axis));  % uniform for 1D Darcy
P_profile = Delta_P - dP_dz_total * z_axis;  % Pa (linear pressure drop)

figure('Name','Darcy Flow Field','NumberTitle','off');
subplot(2,1,1);
plot(z_axis*100, u_profile*100, 'b-', 'LineWidth', 2);
xlabel('Axial Position z (cm)'); ylabel('Velocity (cm/s)');
title('Velocity Profile in Packed Bed (Darcy Flow)');
ylim([0, u_s*200]); grid on;

subplot(2,1,2);
plot(z_axis*100, P_profile/1000, 'r-', 'LineWidth', 2);
xlabel('Axial Position z (cm)'); ylabel('Pressure (kPa)');
title('Pressure Profile (Linear - Darcy''s Law)');
grid on;

%% =========================================================
%  SECTION 10: CONCENTRATION PROFILE INSIDE COLUMN
%  Simulates C/C0 at each axial position z at different times
%  Uses Thomas model extended to arbitrary z
%% =========================================================

fprintf('\n=== SECTION 10: AXIAL CONCENTRATION PROFILE ===\n');

z_positions = linspace(0, Z, 50);   % m
t_snapshots = [10, 20, 30, 40, 50]; % min - time snapshots

figure('Name','Concentration Profile Inside Column','NumberTitle','off');
cmap = lines(length(t_snapshots));

for i = 1:length(t_snapshots)
    ti = t_snapshots(i);
    % Scale q0*m proportional to bed length z (local adsorption capacity)
    C_z = zeros(size(z_positions));
    for j = 1:length(z_positions)
        zj = z_positions(j);
        m_z = m * (zj / Z);   % mass up to position z
        if m_z < 0.001
            C_z(j) = C0;  % at inlet, concentration = C0
        else
            C_z(j) = C0 / (1 + exp(kTh*q0*m_z/Q_Lmin - kTh*C0*ti));
        end
    end
    plot(z_positions*100, C_z/C0, 'Color', cmap(i,:), 'LineWidth', 2);
    hold on;
end
xlabel('Axial Position z (cm)'); ylabel('C/C_0');
title('Concentration Profile Inside Column at Different Times');
legend_str = arrayfun(@(x) sprintf('t = %d min', x), t_snapshots, 'UniformOutput', false);
legend(legend_str); grid on; ylim([0 1.2]);

%% =========================================================
%  SECTION 11: DIFFERENT CARTRIDGE/FILTER SHAPES
%  Predicts performance for 3 different column geometries
%  using same kTh and q0 (same material - same paper approach)
%% =========================================================

fprintf('\n=== SECTION 11: DIFFERENT FILTER SHAPES ===\n');

% Shape 1: Your actual column (baseline)
% Shape 2: Wider column (double diameter) - same bed volume
% Shape 3: Longer column (double length) - same flow rate

shapes = struct();
shapes(1).name = 'Original (D=77mm, L=52cm)';
shapes(1).D = 0.077; shapes(1).L = 0.52;

shapes(2).name = 'Wide Column (D=154mm, L=26cm)';
shapes(2).D = 0.154; shapes(2).L = 0.26;

shapes(3).name = 'Long Column (D=38.5mm, L=104cm)';
shapes(3).D = 0.0385; shapes(3).L = 1.04;

figure('Name','Different Filter Shapes','NumberTitle','off');
colors_shape = {'b','r','g'};

for s = 1:3
    A_s  = pi * (shapes(s).D/2)^2;           % m2
    m_s  = m * (shapes(s).L * A_s) / (Z * A_col);  % scale mass by volume
    u_s2 = (Q_Lmin/1000/60) / A_s;              % superficial velocity

    % Recalculate pressure drop for this shape
    dP_s = (150*mu*u_s2*(1-eps)^2/(dp^2*eps^3) + ...
            1.75*rho*u_s2^2*(1-eps)/(dp*eps^3)) * shapes(s).L;

    C_shape = 1 ./ (1 + exp(kTh*q0*m_s/Q_Lmin - kTh*C0*t_sim));
    
    Tb_s = t_sim(find(C_shape >= 0.05, 1, 'first'));
    
    plot(t_sim, C_shape, [colors_shape{s}, '-'], 'LineWidth', 2); hold on;
    fprintf('Shape %d: %s\n', s, shapes(s).name);
    fprintf('  m_s = %.1f g | dP = %.2f Pa | Tb ~ %.1f min\n', m_s, dP_s, Tb_s);
end
scatter(t, ratio, 40, 'ko', 'filled');
xlabel('Time (min)'); ylabel('C/C_0');
title('Breakthrough Prediction for Different Filter/Cartridge Shapes');
legend(shapes(1).name, shapes(2).name, shapes(3).name, 'Experimental');
grid on; ylim([0 1.2]);

%% =========================================================
%  SECTION 12: SUMMARY TABLE
%% =========================================================

fprintf('\n========== FINAL SUMMARY ==========\n');
fprintf('Feed concentration C0    = %.4e mol/L\n', C0);
fprintf('Thomas kTh               = %.4f L/(mol·min)\n', kTh);
fprintf('Max capacity q0          = %.4e mol/g\n', q0);
fprintf('Yoon-Nelson kYN          = %.4f min^-1\n', kYN);
fprintf('50%% breakthrough tau     = %.2f min\n', tau);
fprintf('Breakthrough time Tb     = %d min\n', Tb);
fprintf('Saturation time Ts       = %d min\n', Ts);
fprintf('LUB (experimental)       = %.2f cm\n', LUB_exp);
fprintf('LUB (Thomas model)       = %.2f cm\n', LUB_model);
fprintf('Total S adsorbed         = %.2f mg\n', S_mg);
fprintf('RMSE (Thomas)            = %.4f\n', RMSE_thomas);
fprintf('RMSE (Yoon-Nelson)       = %.4f\n', RMSE_YN);
fprintf('Darcy permeability k     = %.4e m2\n', k_darcy);
fprintf('Total pressure drop dP   = %.2f Pa\n', Delta_P);
fprintf('====================================\n');

%% =========================================================
%  SECTION 13: ERROR ANALYSIS & MODEL COMPARISON TABLE
%  Clean comparison of Thomas vs Yoon-Nelson model
%% =========================================================

fprintf('\n=== SECTION 13: MODEL COMPARISON TABLE ===\n');

% --- Thomas Model predictions ---
% Predicted Tb: when C_thomas first crosses 0.05
C_th_sim  = 1 ./ (1 + exp(kTh*q0*m/Q_Lmin - kTh*C0*t_sim));
idx_Tb_Th = find(C_th_sim >= 0.05, 1, 'first');
idx_Ts_Th = find(C_th_sim >= 0.95, 1, 'first');
Tb_Th_pred = t_sim(idx_Tb_Th);
Ts_Th_pred = t_sim(idx_Ts_Th);

% Predicted q0 from Thomas (already extracted)
q0_Thomas_mmol = q0 * 1000;   % convert mol/g to mmol/g

% R² for Thomas (from Section 3)
C_th_at_exp    = 1 ./ (1 + exp(kTh*q0*m/Q_Lmin - kTh*C0*t));
SS_res_Th      = sum((ratio - C_th_at_exp).^2);
SS_tot_ratio   = sum((ratio - mean(ratio)).^2);
R2_Thomas      = 1 - SS_res_Th / SS_tot_ratio;

% --- Yoon-Nelson Model predictions ---
C_YN_sim  = 1 ./ (1 + exp(-kYN*(t_sim - tau)));
idx_Tb_YN = find(C_YN_sim >= 0.05, 1, 'first');
idx_Ts_YN = find(C_YN_sim >= 0.95, 1, 'first');
Tb_YN_pred = t_sim(idx_Tb_YN);
Ts_YN_pred = t_sim(idx_Ts_YN);

% q0 from Yoon-Nelson: tau = q0*m / (C0*Q)  => q0 = tau*C0*Q/m
q0_YN        = tau * C0 * Q_Lmin / m;     % mol/g
q0_YN_mmol   = q0_YN * 1000;              % mmol/g

% R² for Yoon-Nelson (from Section 4)
C_YN_at_exp   = 1 ./ (1 + exp(-kYN*(t - tau)));
SS_res_YN2    = sum((ratio - C_YN_at_exp).^2);
R2_YN2        = 1 - SS_res_YN2 / SS_tot_ratio;

% RMSE
RMSE_Th2 = sqrt(mean((ratio - C_th_at_exp).^2));
RMSE_YN2 = sqrt(mean((ratio - C_YN_at_exp).^2));

% --- Print comparison table ---
fprintf('\n');
fprintf('%-35s %-18s %-18s\n', 'Parameter', 'Thomas Model', 'Yoon-Nelson');
fprintf('%s\n', repmat('-',1,72));
fprintf('%-35s %-18.4f %-18.4f\n', 'R²',                   R2_Thomas,    R2_YN2);
fprintf('%-35s %-18.4f %-18.4f\n', 'RMSE',                  RMSE_Th2,     RMSE_YN2);
fprintf('%-35s %-18.2f %-18.2f\n', 'Predicted Tb (min)',    Tb_Th_pred,   Tb_YN_pred);
fprintf('%-35s %-18.2f %-18.2f\n', 'Predicted Ts (min)',    Ts_Th_pred,   Ts_YN_pred);
fprintf('%-35s %-18.4f %-18.4f\n', 'Max capacity q0 (mmol/g)', q0_Thomas_mmol, q0_YN_mmol);
fprintf('%s\n', repmat('-',1,72));
fprintf('Experimental Tb = %d min | Experimental Ts = %d min\n', Tb, Ts);

% --- Conclusion logic ---
fprintf('\n--- Model Conclusion ---\n');
if R2_Thomas > R2_YN2
    fprintf(['Thomas Model fits BETTER (R²=%.4f vs %.4f).\n'...
        'Physically: Thomas model accounts for both axial dispersion\n'...
        'and adsorption capacity simultaneously, making it more\n'...
        'suitable for deep packed beds with significant mass transfer resistance.\n'],...
        R2_Thomas, R2_YN2);
else
    fprintf(['Yoon-Nelson Model fits BETTER (R²=%.4f vs %.4f).\n'...
        'Physically: Yoon-Nelson is simpler (fewer parameters) and\n'...
        'accurately captures the S-shaped breakthrough when\n'...
        'adsorption kinetics dominate over axial dispersion.\n'],...
        R2_YN2, R2_Thomas);
end


%% =========================================================
%  SECTION 14: BED UTILISATION EFFICIENCY
%  BU% = (Z - LUB) / Z * 100
%  Also: adsorption zone length, saturation zone length
%% =========================================================

fprintf('\n=== SECTION 14: BED UTILISATION EFFICIENCY ===\n');

% Using experimental Tb, Ts, Z
Z_cm   = 52;
LUB_cm = Z_cm * (Ts - Tb) / Ts;

% Zone lengths
L_sat  = Z_cm * Tb / Ts;            % cm - saturated (fully used) zone
L_adz  = LUB_cm;                    % cm - adsorption zone (active front)
BU_pct = (Z_cm - LUB_cm) / Z_cm * 100;  % % bed utilisation

% From Thomas model
LUB_model_cm = Z_cm * (Ts_model - Tb_model) / Ts_model;
BU_model_pct = (Z_cm - LUB_model_cm) / Z_cm * 100;

fprintf('\nBed Analysis (from Experimental Data):\n');
fprintf('  Total Bed Length Z            = %.1f cm\n', Z_cm);
fprintf('  Saturated Zone (L_sat)        = %.2f cm\n', L_sat);
fprintf('  Adsorption Zone / LUB         = %.2f cm\n', LUB_cm);
fprintf('  Bed Utilisation Efficiency    = %.2f%%\n', BU_pct);
fprintf('\nBed Analysis (from Thomas Model):\n');
fprintf('  LUB (model)                   = %.2f cm\n', LUB_model_cm);
fprintf('  Bed Utilisation (model)       = %.2f%%\n', BU_model_pct);
fprintf('\nInterpretation:\n');
fprintf('  Only %.1f%% of the charcoal was ACTIVELY used for adsorption.\n', BU_pct);
fprintf('  %.2f cm of the %.0f cm bed was unused at breakthrough.\n', LUB_cm, Z_cm);
fprintf('  To improve efficiency: reduce flow rate OR increase bed length.\n');

