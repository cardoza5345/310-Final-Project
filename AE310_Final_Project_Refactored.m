%% AE 310 Final Project - Refactored Analysis Script
% This script keeps the same calculation approach as the working version,
% but reorganizes the output, figure titles, line colors, and printed results.
%
% Sections included:
% Part A: Wing-box geometry
% Part B: Wing loading, shear, moment, and torque
% Part D: Root bending stress and shear flow
% Part C: Deflection and twist

clear; clc; close all;

%% PLOT STYLE
% ============================================================

set(groot,'defaultAxesFontSize',12);
set(groot,'defaultAxesFontName','Times New Roman');

colTO = [0.00 0.45 0.55];      % takeoff: teal
colCR = [0.80 0.25 0.10];      % cruise: burnt orange
colTO2 = [0.35 0.20 0.65];     % alternate takeoff
colCR2 = [0.15 0.55 0.20];     % alternate cruise
shadeTO = [0.00 0.45 0.55];
shadeCR = [0.80 0.25 0.10];

fprintf('\n============================================================\n');
fprintf('AE 310 FINAL PROJECT STRUCTURAL ANALYSIS OUTPUT\n');
fprintf('============================================================\n');

%% ============================================================
% PART A - WING BOX GEOMETRY
% ============================================================

disp('Part A: Wing Box Geometry');

% Wing-box vertex coordinates [m]
A = [0.025 0.016775];
B = [0.1 0.025825];
C = [0.175 0.014625];
D = [0.175 -0.008825];
E = [0.1 -0.01105];
F = [0.025 -0.007725];
wing_skin_thickness = 0.0025;
spar_thickness = 0.006;

% Member area calulcations (all in m^2)
dY = [B(1)-A(1), C(1)-B(1), D(1)-E(1), E(1)-F(1), ...
      A(1)-F(1), B(1)-E(1), C(1)-D(1)];
dZ = [B(2)-A(2), C(2)-B(2), D(2)-E(2), E(2)-F(2), ...
      A(2)-F(2), B(2)-E(2), C(2)-D(2)];
member_lengths = sqrt((dY.^2)+(dZ.^2));
thicknesses = [wing_skin_thickness wing_skin_thickness wing_skin_thickness ...
    wing_skin_thickness spar_thickness spar_thickness spar_thickness];
member_areas = member_lengths.*thicknesses;

spar_cap_area = 0.001; 
total_cs_area = sum(member_areas) + spar_cap_area*6;

% Member centroid calculations
AB_cent = [((A(1) + B(1)))/2, ((A(2) + B(2)))/2];
BC_cent = [((B(1) + C(1)))/2, ((B(2) + C(2)))/2];
EF_cent = [((E(1) + F(1)))/2, ((E(2) + F(2)))/2];
DE_cent = [((D(1) + E(1)))/2, ((D(2) + E(2)))/2];
AF_cent = [((F(1) + A(1)))/2, ((F(2) + A(2)))/2];
BE_cent = [((B(1) + E(1)))/2, ((B(2) + E(2)))/2];
CD_cent = [((C(1) + D(1)))/2, ((C(2) + D(2)))/2];
member_Ycentroids = [AB_cent(1), BC_cent(1), DE_cent(1), EF_cent(1), AF_cent(1), BE_cent(1), CD_cent(1)];
member_Zcentroids = [AB_cent(2), BC_cent(2), DE_cent(2), EF_cent(2), AF_cent(2), BE_cent(2), CD_cent(2)];

% Wing centroids
wing_Ycentroid = sum(member_areas.*member_Ycentroids)/sum(member_areas);
wing_Zcentroid = sum(member_areas.*member_Zcentroids)/sum(member_areas);

theta_member = atan2(dZ,dY);
dYc = member_Ycentroids - wing_Ycentroid;
dZc = member_Zcentroids - wing_Zcentroid;

% Local strip inertias and transformation to centroidal y-z axes
member_Iy = (1/12)*thicknesses.*(member_lengths.^3);
member_Iz = (1/12)*member_lengths.*(thicknesses.^3);
% Inertia about centroid
member_Iyy = member_Iy.*cos(theta_member).^2 + member_Iz.*sin(theta_member).^2 + member_areas.*dZc.^2;
member_Izz = member_Iy.*sin(theta_member).^2 + member_Iz.*cos(theta_member).^2 + member_areas.*dYc.^2;
member_Iyz = (member_Iz - member_Iy).*sin(theta_member).*cos(theta_member) + member_areas.*dYc.*dZc;

% Spar cap parallel-axis contribution
capCoords = [A; B; B; C; D; E; E; F];
cap_Ycoords = capCoords(:,1);
cap_Zcoords = capCoords(:,2);

Iyy_caps = sum(spar_cap_area.*(cap_Zcoords - wing_Zcentroid).^2);
Izz_caps = sum(spar_cap_area.*(cap_Ycoords - wing_Ycentroid).^2);
Iyz_caps = sum(spar_cap_area.*((cap_Ycoords - wing_Ycentroid).*(cap_Zcoords - wing_Zcentroid)));

% Total intertia
Iyy_wing = sum(member_Iyy) + Iyy_caps;
Izz_wing = sum(member_Izz) + Izz_caps;
Iyz_wing = sum(member_Iyz) + Iyz_caps;

disp('Part A Geometry Results:');
fprintf('Total cross-section area = %.4e m^2\n', total_cs_area);
fprintf('Centroid ybar = %.4f m\n', wing_Ycentroid);
fprintf('Centroid zbar = %.4f m\n', wing_Zcentroid);
fprintf('Iyy about centroid = %.4e m^4\n', Iyy_wing);
fprintf('Izz about centroid = %.4e m^4\n', Izz_wing);
fprintf('Iyz about centroid = %.4e m^4\n', Iyz_wing);

%% ============================================================
% PART B - SPANWISE LOADS, SHEAR, MOMENT, AND TORQUE
% ============================================================

fprintf('\n\n==================== PART B: LOAD ANALYSIS ====================\n');

g = 9.81;
b = 60; % full wingspan [m]
wing_length = 30; % root-to-tip wing length [m]
fuselage_width = 2; % fuselage width [m]
c = 2.5; % chord [m]
W_gross = 800e3; % aircraft gross weight [N]
m_plane = W_gross/g;
g_to = 1.25*g;

% Fuel area calculation from original breakdown
Af_1 = 0.5*(25.825 - 16.775)*75;
Af_2 = 0.5*(25.825 - 14.625)*75;
Af_3 = 0.5*(11.05 - 7.725)*75;
Af_4 = 0.5*75*(11.05 - 8.825);
Af_5 = 75*(16.775 - (-7.725));
Af_6 = 75*(14.625 + 8.825);
A_fuel = (Af_1 + Af_2 + Af_3 + Af_4 + Af_5 + Af_6)/10000;

rho_fuel = 0.75*1000;
wing_fuel_length = 0.70*wing_length;
wing_fuel_P = 20000;
volume_fuel = A_fuel*wing_fuel_length;
mass_fuel = rho_fuel*volume_fuel;

w_fuel_to = mass_fuel*1.25*g;
w_fuel_cr = mass_fuel*g;
Wfuel_per_m_to = w_fuel_to/wing_fuel_length;
Wfuel_per_m_cr = w_fuel_cr/wing_fuel_length;

fprintf('\nFuel and Wing Loading Inputs:\n');
fprintf('Fuel cross-sectional area          = %.6f m^2\n', A_fuel);
fprintf('Fuel volume in wing                = %.6f m^3\n', volume_fuel);
fprintf('Fuel mass per wing                 = %.6f kg\n', mass_fuel);
fprintf('Fuel weight, takeoff load case     = %.6f kN\n', w_fuel_to/1000);
fprintf('Fuel weight, cruise load case      = %.6f kN\n', w_fuel_cr/1000);
fprintf('Fuel load per meter, takeoff       = %.6f kN/m\n', Wfuel_per_m_to/1000);
fprintf('Fuel load per meter, cruise        = %.6f kN/m\n', Wfuel_per_m_cr/1000);

% Schrenk lift distribution
L_to = 0.5*(m_plane*g_to);
L_cr = 0.5*(m_plane*g);

x = linspace(0,b/2,50000);
S = c*b;

L_ell_to = (2*L_to)/(pi*b)*sqrt(1 - (2*x/b).^2);
L_plan_to = (L_to/S)*c*ones(size(x));

L_ell_cr = (2*L_cr)/(pi*b)*sqrt(1 - (2*x/b).^2);
L_plan_cr = (L_cr/S)*c*ones(size(x));

L_schrenk_to = 0.5*(L_ell_to + L_plan_to);
L_schrenk_cr = 0.5*(L_ell_cr + L_plan_cr);

LF_total_to = trapz(x,L_schrenk_to);
LF_total_cr = trapz(x,L_schrenk_cr);

fprintf('\nLift Distribution Results:\n');
fprintf('Integrated lift per wing, takeoff  = %.6f kN\n', LF_total_to/1000);
fprintf('Integrated lift per wing, cruise   = %.6f kN\n', LF_total_cr/1000);
fprintf('Peak lift intensity, takeoff       = %.6f kN/m\n', max(L_schrenk_to)/1000);
fprintf('Peak lift intensity, cruise        = %.6f kN/m\n', max(L_schrenk_cr)/1000);

figure; hold on;
plot(x,L_schrenk_to/1000,'-','Color',colTO,'LineWidth',2.1);
plot(x,L_schrenk_cr/1000,'-.','Color',colCR,'LineWidth',2.1);
grid on; box on;
xlabel('Span Location x [m]');
ylabel('Lift Intensity [kN/m]');
title('Schrenk-Based Lift Loading Along the Semi-Span');
legend('Takeoff case','Cruise case','Location','southeast');

% Engine and thrust values
engine_loc = 2;
W_eng = 8e3;
torque_to = 400e3;
torque_cr = 200e3;
thrust_to = 240e3;
thrust_cr = 120e3;
h_thrust = 1.5;

% Root reactions
FrZ_to = W_eng + w_fuel_to - LF_total_to;
FrZ_cr = W_eng + w_fuel_cr - LF_total_cr;
FrY_to = -thrust_to;
FrY_cr = -thrust_cr;

fprintf('\nRoot Reaction Values Used in Shear Calculations:\n');
fprintf('FrZ takeoff                         = %.6f kN\n', FrZ_to/1000);
fprintf('FrZ cruise                          = %.6f kN\n', FrZ_cr/1000);
fprintf('FrY takeoff                         = %.6f kN\n', FrY_to/1000);
fprintf('FrY cruise                          = %.6f kN\n', FrY_cr/1000);

% Shear distributions
cumL_to = cumtrapz(x,L_schrenk_to);
cumL_cr = cumtrapz(x,L_schrenk_cr);

fuel_int_to = Wfuel_per_m_to*min(x,wing_fuel_length);
fuel_int_cr = Wfuel_per_m_cr*min(x,wing_fuel_length);
eng_int = W_eng*(x >= engine_loc);

Vz_to = FrZ_to - fuel_int_to - eng_int + cumL_to;
Vz_cr = FrZ_cr - fuel_int_cr - eng_int + cumL_cr;

Vy_to = FrY_to + thrust_to*(x >= engine_loc);
Vy_cr = FrY_cr + thrust_cr*(x >= engine_loc);

fprintf('\nShear Force Summary:\n');
fprintf('Root Vz takeoff                     = %.6f kN\n', Vz_to(1)/1000);
fprintf('Root Vz cruise                      = %.6f kN\n', Vz_cr(1)/1000);
fprintf('Root Vy takeoff                     = %.6f kN\n', Vy_to(1)/1000);
fprintf('Root Vy cruise                      = %.6f kN\n', Vy_cr(1)/1000);
fprintf('Max |Vz| takeoff                    = %.6f kN at x = %.3f m\n', max(abs(Vz_to))/1000, x(find(abs(Vz_to)==max(abs(Vz_to)),1)));
fprintf('Max |Vz| cruise                     = %.6f kN at x = %.3f m\n', max(abs(Vz_cr))/1000, x(find(abs(Vz_cr)==max(abs(Vz_cr)),1)));
fprintf('Max |Vy| takeoff                    = %.6f kN at x = %.3f m\n', max(abs(Vy_to))/1000, x(find(abs(Vy_to)==max(abs(Vy_to)),1)));
fprintf('Max |Vy| cruise                     = %.6f kN at x = %.3f m\n', max(abs(Vy_cr))/1000, x(find(abs(Vy_cr)==max(abs(Vy_cr)),1)));

figure; hold on;
s1 = area(x,Vz_to/1000); s1.FaceColor = shadeTO; s1.FaceAlpha = 0.15; s1.EdgeColor = 'none';
s2 = area(x,Vz_cr/1000); s2.FaceColor = shadeCR; s2.FaceAlpha = 0.15; s2.EdgeColor = 'none';
plot(x,Vz_to/1000,'-','Color',colTO,'LineWidth',2.0);
plot(x,Vz_cr/1000,'--','Color',colCR,'LineWidth',2.0);
grid on; box on;
xlabel('Span Location x [m]');
ylabel('Vertical Shear V_z [kN]');
title('Vertical Shear Force Along the Wing');
legend('Takeoff shaded area','Cruise shaded area','Takeoff curve','Cruise curve','Location','southeast');

figure; hold on;
s1 = area(x,Vy_to/1000); s1.FaceColor = colTO2; s1.FaceAlpha = 0.15; s1.EdgeColor = 'none';
s2 = area(x,Vy_cr/1000); s2.FaceColor = colCR2; s2.FaceAlpha = 0.15; s2.EdgeColor = 'none';
plot(x,Vy_to/1000,'-','Color',colTO2,'LineWidth',2.0);
plot(x,Vy_cr/1000,':','Color',colCR2,'LineWidth',2.4);
grid on; box on;
xlabel('Span Location x [m]');
ylabel('Chordwise Shear V_y [kN]');
title('Chordwise Shear Force from Engine Thrust');
legend('Takeoff shaded area','Cruise shaded area','Takeoff curve','Cruise curve','Location','southeast');

% Bending moments
My_bend_to = cumtrapz(x,Vz_to);
My_bend_cr = cumtrapz(x,Vz_cr);

My_thrust_to = thrust_to*h_thrust*(x >= engine_loc);
My_thrust_cr = thrust_cr*h_thrust*(x >= engine_loc);

My_to = (My_bend_to + My_thrust_to)/1000;   % kN*m
My_cr = (My_bend_cr + My_thrust_cr)/1000;   % kN*m

Mz_to = min(2*FrY_to - (FrY_to*x),0)/1000;
Mz_cr = min(2*FrY_cr - (FrY_cr*x),0)/1000;

fprintf('\nBending Moment Summary:\n');
fprintf('My root/display value takeoff       = %.6f kN*m\n', My_to(1) - min(My_to));
fprintf('My root/display value cruise        = %.6f kN*m\n', My_cr(1) - min(My_cr));
fprintf('Mz root/display value takeoff       = %.6f kN*m\n', -Mz_to(1));
fprintf('Mz root/display value cruise        = %.6f kN*m\n', -Mz_cr(1));
fprintf('Max |My| takeoff raw                = %.6f kN*m at x = %.3f m\n', max(abs(My_to)), x(find(abs(My_to)==max(abs(My_to)),1)));
fprintf('Max |My| cruise raw                 = %.6f kN*m at x = %.3f m\n', max(abs(My_cr)), x(find(abs(My_cr)==max(abs(My_cr)),1)));
fprintf('Max |Mz| takeoff                    = %.6f kN*m at x = %.3f m\n', max(abs(Mz_to)), x(find(abs(Mz_to)==max(abs(Mz_to)),1)));
fprintf('Max |Mz| cruise                     = %.6f kN*m at x = %.3f m\n', max(abs(Mz_cr)), x(find(abs(Mz_cr)==max(abs(Mz_cr)),1)));

figure; hold on;
My_to_plot = My_to - min(My_to);
My_cr_plot = My_cr - min(My_cr);
s1 = area(x,My_to_plot); s1.FaceColor = shadeTO; s1.FaceAlpha = 0.14; s1.EdgeColor = 'none';
s2 = area(x,My_cr_plot); s2.FaceColor = shadeCR; s2.FaceAlpha = 0.14; s2.EdgeColor = 'none';
plot(x,My_to_plot,'-','Color',colTO,'LineWidth',2.0);
plot(x,My_cr_plot,'--','Color',colCR,'LineWidth',2.0);
grid on; box on;
xlabel('Span Location x [m]');
ylabel('Bending Moment M_y [kN\cdotm]');
title('Spanwise Bending Moment About the y-Axis');
legend('Takeoff shaded area','Cruise shaded area','Takeoff curve','Cruise curve','Location','best');

figure; hold on;
s1 = area(x,-Mz_to); s1.FaceColor = colTO2; s1.FaceAlpha = 0.14; s1.EdgeColor = 'none';
s2 = area(x,-Mz_cr); s2.FaceColor = colCR2; s2.FaceAlpha = 0.14; s2.EdgeColor = 'none';
plot(x,-Mz_to,'-','Color',colTO2,'LineWidth',2.0);
plot(x,-Mz_cr,':','Color',colCR2,'LineWidth',2.4);
grid on; box on;
xlabel('Span Location x [m]');
ylabel('Bending Moment M_z [kN\cdotm]');
title('Spanwise Bending Moment About the z-Axis');
legend('Takeoff shaded area','Cruise shaded area','Takeoff curve','Cruise curve','Location','southeast');

% Torque distribution
Mr_x_to = -torque_to/1000;
Mr_x_cr = -torque_cr/1000;

Mx_to = min(Mr_x_to - (Mr_x_to*0.5*x),0);
Mx_cr = min(Mr_x_cr - (Mr_x_cr*0.5*x),0);

fprintf('\nTorque Summary:\n');
fprintf('Root torque takeoff                 = %.6f kN*m\n', -Mr_x_to);
fprintf('Root torque cruise                  = %.6f kN*m\n', -Mr_x_cr);
fprintf('Max |Mx| takeoff                    = %.6f kN*m at x = %.3f m\n', max(abs(Mx_to)), x(find(abs(Mx_to)==max(abs(Mx_to)),1)));
fprintf('Max |Mx| cruise                     = %.6f kN*m at x = %.3f m\n', max(abs(Mx_cr)), x(find(abs(Mx_cr)==max(abs(Mx_cr)),1)));

figure; hold on;
s1 = area(x,-Mx_to); s1.FaceColor = [0.55 0.35 0.05]; s1.FaceAlpha = 0.15; s1.EdgeColor = 'none';
s2 = area(x,-Mx_cr); s2.FaceColor = [0.10 0.45 0.65]; s2.FaceAlpha = 0.15; s2.EdgeColor = 'none';
plot(x,-Mx_to,'-','Color',[0.55 0.35 0.05],'LineWidth',2.0);
plot(x,-Mx_cr,'-.','Color',[0.10 0.45 0.65],'LineWidth',2.0);
grid on; box on;
xlabel('Span Location x [m]');
ylabel('Torsional Moment M_x [kN\cdotm]');
title('Applied Torsional Moment Distribution');
legend('Takeoff shaded area','Cruise shaded area','Takeoff curve','Cruise curve','Location','southeast');

%% ============================================================
% PART D - ROOT STRESS AND SHEAR FLOW
% ============================================================

fprintf('\n\n==================== PART D: ROOT STRESS ANALYSIS ====================\n');

% Root bending moment values used in your original stress section
Mz_r = [-480e3, -240e3];
My_r = [1369.29, 1200.23];

% Vertex and midpoint check points
stressPts = zeros(14,2);
stressPts(1,:)  = A;
stressPts(2,:)  = (A+B)/2;
stressPts(3,:)  = B;
stressPts(4,:)  = (B+C)/2;
stressPts(5,:)  = C;
stressPts(6,:)  = (C+D)/2;
stressPts(7,:)  = D;
stressPts(8,:)  = (D+E)/2;
stressPts(9,:)  = E;
stressPts(10,:) = (E+F)/2;
stressPts(11,:) = F;
stressPts(12,:) = (F+A)/2;
stressPts(13,:) = A;
stressPts(14,:) = (B+E)/2;

checkNames = {'A';'AB_mid';'B';'BC_mid';'C';'CD_mid';'D';'DE_mid';'E';'EF_mid';'F';'FA_mid';'A_close';'BE_mid'};

yp = stressPts(:,1) - wing_Ycentroid;
zp = stressPts(:,2) - wing_Zcentroid;

stress_den = Iyy_wing*Izz_wing - Iyz_wing^2;
term_z = My_r*Izz_wing + Mz_r*Iyz_wing;
term_y = My_r*Iyz_wing + Mz_r*Iyy_wing;

bending_stress = ((term_z.*zp) - (term_y.*yp))./stress_den;
max_bending = max(bending_stress);
min_bending = min(bending_stress);
N_A = atand(term_z./term_y);

[~,idxMaxTO] = max(bending_stress(:,1));
[~,idxMinTO] = min(bending_stress(:,1));
[~,idxMaxCR] = max(bending_stress(:,2));
[~,idxMinCR] = min(bending_stress(:,2));

fprintf('\nRoot Bending Stress Results:\n');
fprintf('Neutral-axis angle takeoff          = %.6f deg\n', N_A(1));
fprintf('Neutral-axis angle cruise           = %.6f deg\n', N_A(2));
fprintf('Max tensile stress takeoff          = %.6e Pa at %s\n', max_bending(1), checkNames{idxMaxTO});
fprintf('Max compressive stress takeoff      = %.6e Pa at %s\n', min_bending(1), checkNames{idxMinTO});
fprintf('Max tensile stress cruise           = %.6e Pa at %s\n', max_bending(2), checkNames{idxMaxCR});
fprintf('Max compressive stress cruise       = %.6e Pa at %s\n', min_bending(2), checkNames{idxMinCR});

StressTable = table(stressPts(:,1), stressPts(:,2), bending_stress(:,1), bending_stress(:,2), ...
    'VariableNames', {'y_m','z_m','sigma_takeoff_Pa','sigma_cruise_Pa'}, ...
    'RowNames', checkNames);
disp('Bending stress at check points:');
disp(StressTable);

% Neutral axis plot
plotPts = [A; (A+B)/2; B; (B+C)/2; C; (C+D)/2; D; ...
           (D+E)/2; E; (E+F)/2; F; (F+A)/2; A; NaN NaN; (B+E)/2];

figure; hold on;
plot(plotPts(:,1),plotPts(:,2),'-o','Color',colTO2,'LineWidth',1.7,'MarkerFaceColor','w');
plot(wing_Ycentroid,wing_Zcentroid,'ks','MarkerSize',8,'MarkerFaceColor','k');
axis equal; grid on; box on;
xlabel('Chordwise Coordinate y [m]');
ylabel('Thickness Coordinate z [m]');
xlim([0.20 1.80]); ylim([-0.20 0.30]);
title('Root Section Check Points and Neutral-Axis Reference');

theta_NA = 90 - mean(N_A);
m_NA = tand(theta_NA);
x_line = linspace(0.20,1.80,200);
z_line = m_NA*(x_line - wing_Ycentroid) + wing_Zcentroid;
plot(x_line,z_line,'--','Color',colCR,'LineWidth',2.0);
legend('Stress check points','Centroid','Neutral-axis reference','Location','best');

% Transverse shear flow
Vy_root = [FrY_to, FrY_cr];
Vz_root = [FrZ_to, FrZ_cr];

delta_inertia = Iyy_wing*Izz_wing - Iyz_wing^2;
S_z = cumsum(member_areas.*member_Zcentroids);
S_y = cumsum(member_areas.*member_Ycentroids);

q_shear = zeros(2,numel(member_areas));
for k = 1:2
    q_shear(k,:) = (Vy_root(k)*Iyz_wing - Vz_root(k)*Izz_wing)/delta_inertia.*S_z ...
                 + (Vz_root(k)*Iyz_wing - Vy_root(k)*Iyy_wing)/delta_inertia.*S_y;
end

qTransTable = table(q_shear(1,:).',q_shear(2,:).', ...
    'VariableNames', {'q_trans_takeoff_Npm','q_trans_cruise_Npm'}, ...
    'RowNames', memberNames);
disp('Transverse shear-flow table:');
disp(qTransTable);

% Two-cell torque shear flow
cell1_y = [A(1), B(1), E(1), F(1)];
cell1_z = [A(2), B(2), E(2), F(2)];
A1 = polyarea(cell1_y,cell1_z);

cell2_y = [B(1), C(1), D(1), E(1)];
cell2_z = [B(2), C(2), D(2), E(2)];
A2 = polyarea(cell2_y,cell2_z);

idx1 = [1,6,4,5];
idx2 = [2,7,3,6];

sum1 = sum(member_lengths(idx1)./thicknesses(idx1));
sum2 = sum(member_lengths(idx2)./thicknesses(idx2));

Tapp = [torque_to, torque_cr];
q1 = zeros(1,2);
q2 = zeros(1,2);
qBE = zeros(1,2);

for k = 1:2
    q1(k) = Tapp(k)/(2*(A1 + A2*(sum1/sum2)));
    q2(k) = q1(k)*(sum1/sum2);
    qBE(k) = q1(k) - q2(k);
end

q_t_member = zeros(7,2);
idx_cell1 = [1,6,4,5];
idx_cell2 = [2,7,3,6];

for k = 1:2
    for i = 1:7
        if i == 6
            q_t_member(i,k) = qBE(k);
        elseif ismember(i,idx_cell1)
            q_t_member(i,k) = q1(k);
        elseif ismember(i,idx_cell2)
            q_t_member(i,k) = q2(k);
        end
    end
end

fprintf('\nTwo-Cell Torque Properties:\n');
fprintf('Cell 1 area                         = %.6e m^2\n', A1);
fprintf('Cell 2 area                         = %.6e m^2\n', A2);
fprintf('sum(L/t) cell 1                     = %.6e\n', sum1);
fprintf('sum(L/t) cell 2                     = %.6e\n', sum2);
fprintf('q1 takeoff / cruise                 = %.6e / %.6e N/m\n', q1(1), q1(2));
fprintf('q2 takeoff / cruise                 = %.6e / %.6e N/m\n', q2(1), q2(2));
fprintf('qBE takeoff / cruise                = %.6e / %.6e N/m\n', qBE(1), qBE(2));

qTorqueTable = table(q_t_member(:,1),q_t_member(:,2), ...
    'VariableNames', {'q_torque_takeoff_Npm','q_torque_cruise_Npm'}, ...
    'RowNames', memberNames);
disp('Torque-only shear-flow table:');
disp(qTorqueTable);

% Combined shear flow and shear stress
q_total = zeros(7,2);
for k = 1:2
    for i = 1:7
        q_total(i,k) = q_shear(k,i) + q_t_member(i,k);
    end
end

tau = q_total./thicknesses';

[~,idxTauTO] = max(abs(tau(:,1)));
[~,idxTauCR] = max(abs(tau(:,2)));

qTotalTable = table(q_total(:,1),q_total(:,2),tau(:,1),tau(:,2), ...
    'VariableNames', {'q_total_takeoff_Npm','q_total_cruise_Npm','tau_takeoff_Pa','tau_cruise_Pa'}, ...
    'RowNames', memberNames);
disp('Combined shear-flow and shear-stress table:');
disp(qTotalTable);

fprintf('\nCombined Shear Result Summary:\n');
fprintf('Max |tau| takeoff                   = %.6e Pa at member %s\n', tau(idxTauTO,1), memberNames{idxTauTO});
fprintf('Max |tau| cruise                    = %.6e Pa at member %s\n', tau(idxTauCR,2), memberNames{idxTauCR});
fprintf('Takeoff max shear location          = y %.6f m, z %.6f m\n', member_Ycentroids(idxTauTO), member_Zcentroids(idxTauTO));
fprintf('Cruise max shear location           = y %.6f m, z %.6f m\n', member_Ycentroids(idxTauCR), member_Zcentroids(idxTauCR));

%% ============================================================
% PART C - DEFLECTION AND TWIST
% ============================================================

fprintf('\n\n==================== PART C: DEFORMATION ANALYSIS ====================\n');

E_mod = 71.7e9;
nu = 0.33;
G_mod = E_mod/(2*(1+nu));

w_L = wing_length;
x_eng = engine_loc;

% This keeps the same axial-deformation area conversion as your submitted code.
A_cm2 = area_members_total;
A_axial = A_cm2*1e-4;

xC1 = linspace(0,w_L,1000).';
N_to = thrust_to*(xC1 <= x_eng);
N_cr = thrust_cr*(xC1 <= x_eng);

delta_to = cumtrapz(xC1,N_to)/(E_mod*A_axial);
delta_cr = cumtrapz(xC1,N_cr)/(E_mod*A_axial);

fprintf('\nAxial Deformation Results:\n');
fprintf('Effective axial area used           = %.6e m^2\n', A_axial);
fprintf('Tip axial deformation takeoff       = %.6e m\n', delta_to(end));
fprintf('Tip axial deformation cruise        = %.6e m\n', delta_cr(end));

figure; hold on;
plot(xC1,delta_to,'-','Color',[0.10 0.35 0.70],'LineWidth',2.0);
plot(xC1,delta_cr,'--','Color',[0.85 0.45 0.05],'LineWidth',2.0);
grid on; box on;
xlabel('Span Location x [m]');
ylabel('Axial Extension \delta_x [m]');
title('Axial Extension from Engine Thrust');
legend('Takeoff case','Cruise case','Location','southeast');

% Bending deflections
xC = linspace(0,w_L,50000).';
dx = xC(2)-xC(1);

My_kNm = [-My_to; -My_cr];
Mz_kNm = [-Mz_to; -Mz_cr];

w_z = zeros(2,numel(xC));
w_y = zeros(2,numel(xC));

for i = 1:2
    My_Nm = My_kNm(i,:)*1e3;
    Mz_Nm = Mz_kNm(i,:)*1e3;

    kappa_z = My_Nm/(E_mod*Iyy_wing);
    kappa_y = Mz_Nm/(E_mod*Izz_wing);

    slope_z = cumtrapz(kappa_z)*dx;
    slope_y = cumtrapz(kappa_y)*dx;

    w_z(i,:) = cumtrapz(slope_z)*dx;
    w_y(i,:) = cumtrapz(slope_y)*dx;
end

fprintf('\nBending Deflection Results:\n');
fprintf('Tip vertical deflection takeoff     = %.6e m\n', w_z(1,end));
fprintf('Tip vertical deflection cruise      = %.6e m\n', w_z(2,end));
fprintf('Tip chordwise deflection takeoff    = %.6e m = %.6f mm\n', w_y(1,end), w_y(1,end)*1000);
fprintf('Tip chordwise deflection cruise     = %.6e m = %.6f mm\n', w_y(2,end), w_y(2,end)*1000);

figure; hold on;
plot(xC,w_z(1,:),'-','Color',[0.20 0.55 0.25],'LineWidth',2.0);
plot(xC,w_z(2,:),'--','Color',[0.55 0.10 0.25],'LineWidth',2.0);
grid on; box on;
xlabel('Span Location x [m]');
ylabel('Vertical Displacement w_z [m]');
title('Vertical Bending Displacement Along the Span');
legend('Takeoff case','Cruise case','Location','best');

figure; hold on;
plot(xC,w_y(1,:)*1000,'-','Color',[0.45 0.15 0.60],'LineWidth',2.0);
plot(xC,w_y(2,:)*1000,':','Color',[0.05 0.60 0.75],'LineWidth',2.4);
grid on; box on;
xlabel('Span Location x [m]');
ylabel('Chordwise Displacement w_y [mm]');
title('Chordwise Bending Displacement Along the Span');
legend('Takeoff case','Cruise case','Location','best');

% Twist
J1 = 4*A1^2/sum1;
J2 = 4*A2^2/sum2;
J_total = J1 + J2;

T_int_to = torque_to*(xC <= engine_loc);
T_int_cr = torque_cr*(xC <= engine_loc);

phi_to = cumtrapz(xC,T_int_to/(G_mod*J_total));
phi_cr = cumtrapz(xC,T_int_cr/(G_mod*J_total));

phi_to_deg = phi_to*(180/pi);
phi_cr_deg = phi_cr*(180/pi);

fprintf('\nTorsional Rotation Results:\n');
fprintf('J1                                  = %.6e m^4\n', J1);
fprintf('J2                                  = %.6e m^4\n', J2);
fprintf('J total                             = %.6e m^4\n', J_total);
fprintf('Tip twist takeoff                   = %.6e rad = %.6f deg\n', phi_to(end), phi_to_deg(end));
fprintf('Tip twist cruise                    = %.6e rad = %.6f deg\n', phi_cr(end), phi_cr_deg(end));

figure; hold on;
plot(xC,phi_to_deg,'-','Color',[0.90 0.55 0.05],'LineWidth',2.1);
plot(xC,phi_cr_deg,'-.','Color',[0.25 0.50 0.15],'LineWidth',2.1);
grid on; box on;
xlabel('Span Location x [m]');
ylabel('Twist Angle \phi [deg]');
title('Torsional Rotation Profile of the Wing');
legend('Takeoff case','Cruise case','Location','best');

%% ============================================================
% FINAL SUMMARY
% ============================================================

fprintf('\n\n==================== FINAL SUMMARY TABLE ====================\n');

SummaryNames = {
    'Area total [m^2]'
    'ybar [m]'
    'zbar [m]'
    'Iyy [m^4]'
    'Izz [m^4]'
    'Iyz [m^4]'
    'Lift takeoff [kN]'
    'Lift cruise [kN]'
    'Root Vz takeoff [kN]'
    'Root Vz cruise [kN]'
    'Root Vy takeoff [kN]'
    'Root Vy cruise [kN]'
    'Root torque takeoff [kN*m]'
    'Root torque cruise [kN*m]'
    'Tip axial takeoff [m]'
    'Tip axial cruise [m]'
    'Tip vertical deflection takeoff [m]'
    'Tip vertical deflection cruise [m]'
    'Tip chordwise deflection takeoff [mm]'
    'Tip chordwise deflection cruise [mm]'
    'Tip twist takeoff [deg]'
    'Tip twist cruise [deg]'
    };

SummaryValues = [
    area_members_total
    wing_Ycentroid
    wing_Zcentroid
    Iyy_wing
    Izz_wing
    Iyz_wing
    LF_total_to/1000
    LF_total_cr/1000
    Vz_to(1)/1000
    Vz_cr(1)/1000
    Vy_to(1)/1000
    Vy_cr(1)/1000
    -Mr_x_to
    -Mr_x_cr
    delta_to(end)
    delta_cr(end)
    w_z(1,end)
    w_z(2,end)
    w_y(1,end)*1000
    w_y(2,end)*1000
    phi_to_deg(end)
    phi_cr_deg(end)
    ];

FinalSummary = table(SummaryValues,'RowNames',SummaryNames);
disp(FinalSummary);

fprintf('\nScript finished successfully.\n');
fprintf('============================================================\n');
