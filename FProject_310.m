clc; clear; close all;

%% Part A
%  Airfoil Cross Section
% coordinates of wing box - meters 
A = [25, 16.775]/100; B = [100, 25.825]/100; C = [175, 14.625]/100; 
D = [175, -8.825]/100;E = [100, -11.05]/100; F = [25, -7.725]/100;

% AREA CALCULATIONS FOR SKIN AND WEBS
% length of members multiplied by thickness 
clc
t_skin = .25/100;   t_web = .6/100; % cm
spar_cap_area = 10/10000; area_caps = spar_cap_area *8; %cm^2

AB = sqrt( (B(1) - A(1))^2 + (B(2) - A(2))^2 ) * t_skin;      %Area in cm^2
BC = sqrt( (B(1) - C(1))^2 + (B(2) - C(2))^2 ) * t_skin;
DE = sqrt( (D(1) - E(1))^2 + (D(2) - E(2))^2 ) * t_skin;
EF = sqrt( (E(1) - F(1))^2 + (E(2) - F(2))^2 ) * t_skin;

AF = (A(2) - F(2)) * t_web;
BE = (B(2) - E(2)) * t_web;
CD = (C(2) - D(2)) * t_web;

area_members_total = AB+BC+CD+EF+AF+BE+CD+area_caps 

% CENTROID CALCULATIONS

AB_centroid = [.5*((A(1) + B(1))),.5*((A(2) + B(2)))];
BC_centroid = [.5*((B(1) + C(1))),.5*((B(2) + C(2)))];
EF_centroid = [.5*((E(1) + F(1))),.5*((E(2) + F(2)))];
DE_centroid = [.5*((D(1) + E(1))),.5*((D(2) + E(2)))];
AF_centroid = [.5*((F(1) + A(1))),.5*((F(2) + A(2)))];
BE_centroid = [.5*((B(1) + E(1))),.5*((B(2) + E(2)))];
CD_centroid = [.5*((C(1) + D(1))),.5*((C(2) + D(2)))];

members_area    = [AB, BC, EF, DE, AF, BE, CD];
centroidY = [AB_centroid(1), BC_centroid(1), EF_centroid(1), ...
              DE_centroid(1), AF_centroid(1), BE_centroid(1), CD_centroid(1)];
centroidZ = [AB_centroid(2), BC_centroid(2), EF_centroid(2), ...
              DE_centroid(2), AF_centroid(2), BE_centroid(2), CD_centroid(2)];

ybar = sum(members_area .* centroidY) / sum(members_area)
zbar = sum(members_area .* centroidZ) / sum(members_area)

% INERTIA CALCULATIONS ABOUT GLOBAL CENTROID

% 1) vector components of each member
dY = [ B(1)-A(1),  C(1)-B(1),  D(1)-E(1),  F(1)-E(1),  A(1)-F(1),  E(1)-B(1),  D(1)-C(1) ];
dZ = [ B(2)-A(2),  C(2)-B(2),  D(2)-E(2),  F(2)-E(2),  A(2)-F(2),  E(2)-B(2),  D(2)-C(2) ];

%  member lengths and local thickness vector
L   = sqrt(dY.^2 + dZ.^2);    % length of each strip
t   = [ t_skin, t_skin, t_skin, t_skin, t_web, t_web, t_web ];

%  area of each strip, orientation, and offset from global centroid
A_elem   = L .* t;
theta    = atan2(dZ, dY);     % angle w.r.t. y-axis
dyc      = centroidY - ybar;  % y-offset of each centroid
dzc      = centroidZ - zbar;  % z-offset of each centroid

%  local (centroidal) inertias in member axes
Iyy_prime = (1/12)* t .* L.^3;  % axis along member
Izz_prime = (1/12) * L .* t.^3 ;        % axis perpendicular to member

%  rotate + parallel‐axis for each member
Iyy_e = Iyy_prime.*cos(theta).^2 + Izz_prime.*sin(theta).^2 + A_elem.*dzc.^2;
Izz_e = Iyy_prime.*sin(theta).^2 + Izz_prime.*cos(theta).^2 + A_elem.*dyc.^2;
Iyz_e = (Izz_prime - Iyy_prime).*sin(theta).*cos(theta) + A_elem.*dyc.*dzc;

% Inertia Spar Caps
capCoords = [ A;  B;  B;  C;  D;  E;  E;  F ];
capY      = capCoords(:,1);
capZ      = capCoords(:,2);

dYcap      = capY - ybar;
dZcap      = capZ - zbar;

% pure parallel‐axis terms for 8 caps
Iyy_caps = sum( spar_cap_area .* dZcap.^2 );
Izz_caps = sum( spar_cap_area .* dYcap.^2 );
Iyz_caps = sum( spar_cap_area .* (dYcap.*dZcap) );

%  sum inertias


Iyy = [sum(Iyy_e) + sum(Iyy_caps)] %m^4
Izz = [sum(Izz_e)+ sum(Izz_caps)] 
Iyz = [sum(Iyz_e)+ sum(Iyz_caps)] 


%% PART B
clc; close all;
%%% Aircraft Values %%%
g = 9.81; %m/s^2
b = 60; %  wingspan (m)
wing_length = 30; % meters, wing length(root to tip)
fueselage_width = 2; %meters, fuselage width
c = 2.5; %meters, root chord length
W_gross = 800*10^3; %N Gross weight of plane
m_plane = W_gross/g;
g_to = 1.25*g; 


% Fuel Calculation - Calculating area of orange cross section 
A1 = .5*(25.825 - 16.775) * 75; A2 = .5* (25.825 - 14.625)* 75;
A3 = .5*(11.05 - 7.725)*75; A4 = .5*75*(11.05 - 8.825);
A5 = 75*(16.775 - -7.725);A6 = 75*(14.625+8.825);
A_sum = (A1+A2+A3+A4+A5+A6) /10000; % m^2
A_fuel = A_sum; %this assumes fuel is stored in cross sectional area

d_fuel = .75*1000; %kg/m^3 
wing_fuel_length = .7*wing_length; %m
wing_fuel_P = 20000; %Pa above surrounding atmospheric pressure
volume_fuel = A_fuel * wing_fuel_length;
mass_fuel = d_fuel * volume_fuel;

w_fuel_to = mass_fuel * 1.25*g; 
w_fuel_cr = mass_fuel * g;
Wfuel_per_m_to = w_fuel_to/wing_fuel_length;
Wfuel_per_m_cr = w_fuel_cr/wing_fuel_length; % 3.358 kN/m


% Part B (a) - Lift Load Distribution 
%Shrenks Approximation - L = Load
L_to = .5*(m_plane  * g_to);  
L_cr = .5*(m_plane * g);

x = linspace(0, b/2, 50000);     % half-span from fuselage to wingtip (m)
S = c * b;               % total wing area
       
% Lift per unit span
L_ell_to = (2 * L_to) / (pi * b) * sqrt(1 - (2 * x / b).^2);
L_plan_to   = (L_to / S) * c * ones(size(x));

L_ell_cr = (2 * L_cr) / (pi * b) * sqrt(1 - (2 * x / b).^2);
L_plan_cr   = (L_cr / S) * c * ones(size(x));

L_schrenk_to = 0.5 * (L_ell_to + L_plan_to);
L_schrenk_cr = 0.5 * (L_ell_cr + L_plan_cr);

% Plot Lift Load Distribution
plot(x, L_schrenk_to/1000, 'b', 'LineWidth', 2); hold on;
plot(x, L_schrenk_cr/1000, '-r','LineWidth', 2);
xlabel('Spanwise position x (m)');
ylabel('Lift per unit span L(x) (kN/m)');
ylim([0 7.5]);
title('Spanwise Lift Distribution across the Wing');
legend('Take–off','Cruise','Location','southeast');
grid on;

% Part B (b)
engine_loc = 2;% m
torque_to = 400000; torque_cr  = 200000; %Nm
thrust_to = 240000; thrust_cr  = 120000; % N

%total Lift Force over 1 wing
LF_total_to = trapz(x, L_schrenk_to);
LF_total_cr = trapz(x, L_schrenk_cr);

%FBD - FR (acting down at wing root)
FrZ_to = 8000 + w_fuel_to - LF_total_to;
FrZ_cr = 8000 + w_fuel_cr - LF_total_cr;

FrY_to = -1 * thrust_to;
FrY_cr = -1 * thrust_cr;

%  engine and fuel 
engine_loc       = 2;           % m from root
W_eng            = 8e3;         % N (engine weight)
F_thrust_to      = 240e3;       % N take-off thrust
F_thrust_cr      = 120e3;       % N cr thrust

% cumulative lift integrals
cumL_to = cumtrapz(x, L_schrenk_to);
cumL_cr = cumtrapz(x, L_schrenk_cr);

% fuel‐weight integration (0-21 meters)      
fuel_int_to     = Wfuel_per_m_to * min(x, wing_fuel_length);
fuel_int_cr     = Wfuel_per_m_cr * min(x, wing_fuel_length);

% engine‐weight contribution (step at engine location)
eng_int = W_eng * (x >= engine_loc);

% vertical shear Vz(x)
Vz_to =  FrZ_to - fuel_int_to - eng_int + cumL_to;
Vz_cr  =  FrZ_cr - fuel_int_cr - eng_int + cumL_cr;

% chordwise shear Vy(x)
Vy_to =  FrY_to + (F_thrust_to  * (x >= engine_loc));
Vy_cr  = FrY_cr +(F_thrust_cr * (x >= engine_loc));

% add vertical lines from (0,0) to the min/max point
y0_to = [Vz_to(1),Vy_to(1)]/1000;
y0_cr = [Vz_cr(1) , Vy_cr(1)]/1000;

% --- plot Vz(x) 
figure; hold on;
a1 = area(x, Vz_to/1000);
a1.FaceColor   = 'b';   
a1.EdgeColor   = 'none';
a1.FaceAlpha   = 0.2;
a2 = area(x, Vz_cr/1000);
a2.FaceColor   = 'r';
a2.EdgeColor   = 'none';
a2.FaceAlpha   = 0.2;
plot(x, Vz_to/1000, 'b-', 'LineWidth', 2); hold on;
plot(x, Vz_cr/1000,  'r--', 'LineWidth', 2);
hold on;
plot([0 0], [0 y0_to(1)], 'b-',  'LineWidth', 2);
plot([0 0], [0 y0_cr(1)],  'r--', 'LineWidth', 2);
ylim([-120 0]);
legend('Take–off','Cruise','Location','Southeast');
xlabel('Span x (m)'); ylabel('Vertical shear V_z (kN)');
title('Spanwise Vertical Shear V_z(x)');
grid on;

%  --plot Vy(x) 
figure; hold on;
b1 = area(x, Vy_to/1000);
b1.FaceColor   = 'b';
b1.EdgeColor   = 'none';
b1.FaceAlpha   = 0.2;

b2 = area(x, Vy_cr/1000);
b2.FaceColor   = 'r';
b2.EdgeColor   = 'none';
b2.FaceAlpha   = 0.2;
plot(x, Vy_to/1000, 'b-', 'LineWidth', 2); hold on;
plot(x, Vy_cr/1000,  'r--', 'LineWidth', 2); hold on;
plot([0 0], [0 y0_to(2)], 'b-',  'LineWidth', 2);
plot([0 0], [0 y0_cr(2)],  'r--', 'LineWidth', 2);
xlabel('Span x (m)'); ylabel('Chordwise shear V_y (kN)');
legend('Take–off','Cruise','Location','Southeast');
title('Spanwise Chordwise Shear V_y(x)');
grid on;

% -- Moment Calculations --
% -- Moment Calculations (including thrust lever arm) --
h_thrust = 1.5;                % vertical offset [m]
My_bend_to = cumtrapz(x, Vz_to);    % N·m
My_bend_cr = cumtrapz(x, Vz_cr);

% thrust‐offset moment about y (zero before engine)
My_thrust_to = F_thrust_to * h_thrust * (x >= engine_loc);
My_thrust_cr = F_thrust_cr * h_thrust * (x >= engine_loc);

% total bending moment about y, converted to kN·m
My_to = (My_bend_to + My_thrust_to) ./ 1000;
My_cr = (My_bend_cr + My_thrust_cr) ./ 1000;

figure; hold on;
a1 = area(x, My_to- min(My_to));
a1.FaceColor   = 'b';   
a1.EdgeColor   = 'none';
a1.FaceAlpha   = 0.2;
a2 = area(x, My_cr- min(My_cr));
a2.FaceColor   = 'r';
a2.EdgeColor   = 'none';
a2.FaceAlpha   = 0.2;
plot(x, My_to - min(My_to), 'b-',  'LineWidth',2); hold on;
plot(x, My_cr - min(My_cr), 'r--','LineWidth',2); hold on
plot([0 0], [0, -min(My_to)], 'b-',  'LineWidth', 2);
plot([0 0], [0, -min(My_cr)],  'r--', 'LineWidth', 2);
xlabel('Span x (m)');
ylabel('Bending moment M_y (kN·m)');
legend('Take–off','Cruise','Location','Best');
title('Spanwise Bending Moment M_y(x)');
grid on;

% --- bending‐moment from Vy: M_z(x) 
Mz_to = min(2*FrY_to - (FrY_to * x),0) ./1000;
Mz_cr = min(2*FrY_cr - (FrY_cr * x),0) ./1000;

figure; hold on;
b1 = area(x, -Mz_to);    % adds shaded area
b1.FaceColor   = 'b';
b1.EdgeColor   = 'none';
b1.FaceAlpha   = 0.2;
b2 = area(x, -Mz_cr);
b2.FaceColor   = 'r';
b2.EdgeColor   = 'none';
b2.FaceAlpha   = 0.2;
plot(x, -Mz_to, 'b-',  'LineWidth',2); hold on;
plot(x, -Mz_cr, 'r--','LineWidth',2); hold on;
plot([0 0], [0, -.002*FrY_to], 'b-',  'LineWidth', 2);
plot([0 0], [0, -.002*FrY_cr],  'r--', 'LineWidth', 2);
xlabel('Span x (m)');
ylabel('Bending moment M_z (kN·m)');
legend('Take–off','Cruise','Location','southeast');
title('Spanwise Bending Moment M_z(x)');
grid on;

% -- Torque Calculations --
Mr_x_to = -torque_to/1000; % resultant torque at wing root - kN*m
Mr_x_cr = -torque_cr/1000; 

Mx_to = min(Mr_x_to - (Mr_x_to * .5*x),0);  % N*m - torque exists only at engine
Mx_cr = min(Mr_x_cr - (Mr_x_cr * .5*x),0);

figure; hold on;
a1 = area(x, -Mx_to);
a1.FaceColor   = 'b';
a1.EdgeColor   = 'none';
a1.FaceAlpha   = 0.2;
a2 = area(x, -Mx_cr);
a2.FaceColor   = 'r';
a2.EdgeColor   = 'none';
a2.FaceAlpha   = 0.2;
plot([0 0], [0, -Mr_x_to], 'b-',  'LineWidth', 2);
plot([0 0], [0, -Mr_x_cr],  'r--', 'LineWidth', 2);
plot(x, -Mx_to, 'b-',  'LineWidth',2);
plot(x, -Mx_cr, 'r--','LineWidth',2);
xlabel('Span x (m)');
ylabel('Torsional moment M_x (N·m)');
legend('Take–off','Cruise','Location','Southeast');
title('Spanwise Torsional Moment M_x(x)');
grid on;

%% PART D (a) - Bending Stress Analysis 
clc; close all
% Find My and Mz at the root of the wing ; 1 = Takeoff , 2 = Cruising
Mz_r = [-480e3, -240e3]; % N
My_r = [1369.29, 1200.23];

% Points at Vertex and Midpoint
P = zeros(13,2);
P(1,:)  = A;            
P(2,:)  = (A+B)/2;      
P(3,:)  = B;           
P(4,:)  = (B+C)/2;      
P(5,:)  = C;            
P(6,:)  = (C+D)/2;     
P(7,:)  = D;            
P(8,:)  = (D+E)/2;     
P(9,:)  = E;           
P(10,:) = (E+F)/2;      
P(11,:) = F;           
P(12,:) = (F+A)/2;   
P(13,:) = A;
P(14,:) = (B+E)/2; 

% -- Distance to centroid (y and z)
y = P(:,1) - ybar;    
z = P(:,2) - zbar;   

% Bending Stress EQ: 
term1_z = My_r * Izz + Mz_r * Iyz;
term2_y = My_r * Iyz + Mz_r * Iyy;
term_denominator = (Iyy * Izz) - Iyz^2;


bending_stress = ( (term1_z .* z) -  (term2_y .* y)) ./term_denominator

max_bending = max(bending_stress) % occurs at C 
min_bending = min(bending_stress) % occurs at C 

N_A = atand(term1_z./term2_y)

% PLOT THE CROSS SECTION W/ NA    - D(a continued)

P = zeros(15,2); 
P(1,:)   = A;            
P(2,:)   = (A+B)/2;      
P(3,:)   = B;           
P(4,:)   = (B+C)/2;      
P(5,:)   = C;            
P(6,:)   = (C+D)/2;     
P(7,:)   = D;            
P(8,:)   = (D+E)/2;     
P(9,:)   = E;           
P(10,:)  = (E+F)/2;      
P(11,:)  = F;           
P(12,:)  = (F+A)/2;   
P(13,:)  = A;           % close the loop
P(14,:)  = [NaN NaN];   % <-- break here
P(15,:)  = (B+E)/2;      % your “cross‐section” point

figure; hold on;
plot(P(:,1), P(:,2), '-o', 'LineWidth', 1.5, 'MarkerFaceColor', 'w');
axis equal;
xlabel('X'); ylabel('Y');
xlim([.20 1.80]); ylim([-.20 .30]);
title('Custom Shape with Line at –5° through Centroid');
grid on;
% centroid + angled line as before...
centroid = [99.6441, 5.4953]/100;
plot(centroid(1), centroid(2), 'ks', 'MarkerSize', 8, 'MarkerFaceColor','k');
theta = 90 - (N_A(1)+N_A(2))/2;                
m = tand(theta);           
xl = xlim;                 
x_line = linspace(xl(1), xl(2), 200);
y_line = m * (x_line - centroid(1)) + centroid(2);
plot(x_line, y_line, 'r--', 'LineWidth', 2);

% PART D(c) – shear flow due to transverse shear
% root shear forces (take‐off and cruise)
Vy_root = [FrY_to, FrY_cr];    % N
Vz_root = [FrZ_to, FrZ_cr];    % N

% Δ from your supplied equation: Δ = Iyy*Izz - Iyz^2
delta = Iyy*Izz - Iyz.^2;

% cumulative first moments of area (about Z and Y axes)
S_z = cumsum(A_elem .* centroidZ);   % ∫ ζ·dA up to each strip
S_y = cumsum(A_elem .* centroidY);   % ∫ ȳ·dA up to each strip

% shear‐flow q0(s) for each strip, for take-off and cruise
q_shear = zeros(2,numel(A_elem));
for k = 1:2
  q_shear(k,:) = (Vy_root(k)*Iyz - Vz_root(k)*Izz)/delta .* S_z ...
               + (Vz_root(k)*Iyz - Vy_root(k)*Iyy)/delta .* S_y;
end


% display shear‐flow per member
memberNames = {'AB','BC','DE','EF','AF','BE','CD'};   % same order as your strips
q_to = q_shear(1,:).';    % take-off
q_cr = q_shear(2,:).';    % cruise

T = table(q_to, q_cr, ...
          'RowNames', memberNames, ...
          'VariableNames', {'Transverse Shear Flow (to)','Transverse Shear Flow (cr)'});
disp(T);

% PART D(d) – two‐cell torque solution with internal web BE
% --- 1) compute cell areas  ---
X1 = [A(1), B(1), E(1), F(1)];   Z1 = [A(2), B(2), E(2), F(2)];
A1 = polyarea(X1, Z1);    % area of upper cell [m²]

X2 = [B(1), C(1), D(1), E(1)];   Z2 = [B(2), C(2), D(2), E(2)];
A2 = polyarea(X2, Z2);    % area of lower cell [m²]

% --- 2) compute ∑(L/t) around each cell (units cancel if L,t both in cm) ---
% indices into your L and t vectors:
idx1 = [1, 6, 4, 5];   % AB, BE, EF, FA  → cell 1
idx2 = [2, 7, 3, 6];   % BC, CD, DE, BE  → cell 2

sum1 = sum( L(idx1) ./ t(idx1) );  
sum2 = sum( L(idx2) ./ t(idx2) );

% --- 3) solve for q1, q2 for take-off & cruise ---
Tapp = [torque_to, torque_cr];    % applied torque [N·m]
q1   = zeros(1,2);
q2   = zeros(1,2);
qBE  = zeros(1,2);

for k = 1:2
  % compatibility → q2 = q1*(sum1/sum2)
  % equilibrium → 2*A1*q1 + 2*A2*q2 = Tapp(k)
  q1(k) = Tapp(k) / (2*( A1 + A2*(sum1/sum2) ));
  q2(k) = q1(k) * (sum1/sum2);
  % internal web sees the difference
  qBE(k) = q1(k) - q2(k);
end

% display torque‐only shear‐flow per member (two‐cell section)

% member names & cell‐membership indices
memberNames = {'AB','BC','DE','EF','AF','BE','CD'};
idx_cell1   = [1,6,4,5];   % AB, BE, EF, AF
idx_cell2   = [2,7,3,6];   % BC, CD, DE, BE

% preallocate
q_t_member = zeros(7,2);  % rows=members, cols=[takeoff, cruise]

% assign per‐member torque shear flow
for k = 1:2
  for i = 1:7
    if i == 6
      % internal web BE carries q1 - q2
      q_t_member(i,k) = qBE(k);
    elseif ismember(i, idx_cell1)
      q_t_member(i,k) = q1(k);
    elseif ismember(i, idx_cell2)
      q_t_member(i,k) = q2(k);
    end
  end
end

% build and display table
T_tor_member = table(q_t_member(:,1), q_t_member(:,2), ...
                     'RowNames',       memberNames, ...
                     'VariableNames', {'Torque Shear Flow (to)','Torque Shear Flow (cr)'});
disp(T_tor_member);


% PART D(e) – superimposed shear‐flow & exponential‐format table

% 1) compute total shear‐flow per member (q_shear from D(c), q_t_member from D(d))
q_total = zeros(7,2);   % rows=members, cols=[takeoff, cruise]
for k = 1:2
  for i = 1:7
    q_total(i,k) = q_shear(k,i) + q_t_member(i,k);  % superposition = addition
  end
end

% 2) optional: compute shear stress per member (N/m^2)
tau = q_total ./ t';    % t is 1×7, so transpose to 7×1

% 3) locate max |τ| for each flight case
[~, idx_to] = max(abs(tau(:,1)));
[~, idx_cr] = max(abs(tau(:,2)));

% 4) build strings in exponential format for display
memberNames = {'AB','BC','DE','EF','AF','BE','CD'};
q_to_str = arrayfun(@(x) sprintf('%.2e', x), q_total(:,1), 'UniformOutput', false);
q_cr_str = arrayfun(@(x) sprintf('%.2e', x), q_total(:,2), 'UniformOutput', false);

% 5) display table of superimposed shear‐flow (N/m)
T_super = table(q_to_str, q_cr_str, ...
                'RowNames',       memberNames, ...
                'VariableNames', {'Total q (to)','Total q (cr)'});
disp(T_super);

% 6) print where the max shear‐stress occurs
fprintf('Max |τ| at take‐off: %s → %s N/m^2\n', ...
        memberNames{idx_to}, sprintf('%.2e', tau(idx_to,1)));
fprintf('Max |τ| at cruise:   %s → %s N/m^2\n', ...
        memberNames{idx_cr}, sprintf('%.2e', tau(idx_cr,2)));

% centroids of each member (from Part A)
y_coords = centroidY;    % [cm]
z_coords = centroidZ;    % [cm]

% find indices of max |τ| from earlier
[~, idx_to] = max(abs(tau(:,1)));
[~, idx_cr] = max(abs(tau(:,2)));

% get locations
y_to = y_coords(idx_to);
z_to = z_coords(idx_to);
y_cr = y_coords(idx_cr);
z_cr = z_coords(idx_cr);

% display in cm
fprintf('Take‐off max |τ| at member %s: y = %.2f cm, z = %.2f cm\n', ...
        memberNames{idx_to}, y_to, z_to);
fprintf('Cruise   max |τ| at member %s: y = %.2f cm, z = %.2f cm\n', ...
        memberNames{idx_cr}, y_cr, z_cr);


%% PART C – Full axial‐deformation δₓ(x) for TO & CR  
clc; close all;
% Variables
E      = 71.7e9;                % Pa
w_L      = wing_length;           % 30 m
x_eng  = engine_loc;            % 2 m from root
A_cm2  = area_members_total;    % your area in cm²
A      = A_cm2 * 1e-4;          % convert to m²

% thrusts
T_to = thrust_to;               % 240e3 N
T_cr = thrust_cr;               % 120e3 N

%  x‐axis discretization
x = linspace(0, w_L, 1000)';

%  piecewise axial load
N_to = T_to * (x <= x_eng);     % N(x) take-off
N_cr = T_cr * (x <= x_eng);     % N(x) cruise

%  integrate to get δ(x)
delta_to = cumtrapz(x, N_to) / (E * A);
delta_cr = cumtrapz(x, N_cr) / (E * A);

figure; hold on;
plot(x, delta_to, 'b-', 'LineWidth',1.5)    % mm
plot(x, delta_cr, 'r--','LineWidth',1.5)    % mm
grid on
xlabel('Spanwise x [m]')
ylabel('Axial deformation \delta_x(x) [m]')
title('Axial stretch along the wing (take-off vs cruise)')
legend('Take-off','Cruise','Location','Southeast');
% The axial deformation is a result of just the thrust force. 

%------------------------------------------------------------------------
% PART C(b) – vectorized bending‐deflection for TO & CR
% 1) pack your moments into matrices (2×N where N = length(x))
My_kNm = [-My_to;   -My_cr];   % kN·m
Mz_kNm = [-Mz_to;   -Mz_cr];   % kN·m

% 2) material & section properties
x    = linspace(0,w_L,50000)';  
dx   = x(2)-x(1);      % uniform step size

% 3) pre‐allocate result arrays
w_z = zeros(2, numel(x));
w_y = zeros(2, numel(x));

% 4) loop over take-off (i=1) and cruise (i=2)
for i = 1:2
  % convert to N·m and compute curvature vectors
  My_Nm    = My_kNm(i,:) * 1e3;
  Mz_Nm    = Mz_kNm(i,:) * 1e3;
  kappa_z  = My_Nm ./ (E * Iyy);   % curvature for w_z
  kappa_y  = Mz_Nm ./ (E * Izz);   % curvature for w_y

  % integrate twice (single-argument cumtrapz assumes Δx=1, so multiply by dx)
  theta_z     = cumtrapz(kappa_z) * dx;
  w_z(i, :)   = cumtrapz(theta_z)   * dx;

  theta_y     = cumtrapz(kappa_y) * dx;
  w_y(i, :)   = cumtrapz(theta_y)   * dx;
end

% --- Figure 1: vertical deflection w_z(x)
figure; hold on;
  plot(x, w_z(1,:), 'b-', 'LineWidth',1.5)
  plot(x, w_z(2,:), 'r--', 'LineWidth',1.5)
grid on
xlabel('Spanwise x [m]')
ylabel('Vertical deflection w_z (m)')
legend('Take–off','Cruise','Location','Best')
title('Spanwise Vertical Deflection w_z(x)')

% --- Figure 2: chordwise deflection w_y(x)
figure; hold on;
  plot(x, w_y(1,:)*1e3, 'b-', 'LineWidth',1.5)
  plot(x, w_y(2,:)*1e3, 'r--', 'LineWidth',1.5)
grid on
xlabel('Spanwise x [m]')
ylabel('Chordwise deflection w_y (mm)')
legend('Take–off','Cruise','Location','Best')
title('Spanwise Chordwise Deflection w_y(x)')


% PART C(c) – Blade twist (torsional rotation) along the span

% Material shear modulus for Al 7075-T6
nu    = 0.33;                  % Poisson’s ratio
G     = E/(2*(1+nu));          % Shear modulus [Pa]

% Cell areas (from Part D(d)) and length/thickness sums
% A1, A2 in m²; sum1 = ∑(L_i/t_i) for cell 1; sum2 for cell 2
% (these were computed earlier in your script)
% J1 = 4 A1^2 / sum1,   J2 = 4 A2^2 / sum2
J1        = 4 * A1^2 / sum1;  
J2        = 4 * A2^2 / sum2;
J_total   = J1 + J2;            % Approximate total polar J [m^4]

% Spanwise discretization (reuse your x from Part B)
% Engine-applied torque (internal) is constant for 0 ≤ x ≤ engine_loc
T_int_to  = torque_to  * (x <= engine_loc);   % [N·m]
T_int_cr  = torque_cr  * (x <= engine_loc);   % [N·m]

% Compute twist angle φ(x) = ∫0^x T(s)/(G J) ds
phi_to  = cumtrapz(x, T_int_to  ./ (G * J_total));   % [rad]
phi_cr  = cumtrapz(x, T_int_cr  ./ (G * J_total));   % [rad]

% Convert to degrees
phi_to_deg = phi_to * (180/pi);
phi_cr_deg = phi_cr * (180/pi);

% Plot spanwise twist
figure; hold on;
plot(x, phi_to_deg, 'b-', 'LineWidth', 2);
plot(x, phi_cr_deg, 'r--','LineWidth', 2);
xlabel('Spanwise x (m)');
ylabel('Twist angle \phi(x) (deg)');
title('Spanwise Twist Distribution');
legend('Take–off','Cruise','Location','Best');
grid on;
















