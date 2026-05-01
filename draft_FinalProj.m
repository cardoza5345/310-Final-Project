close all; clc; clear
%% Part A: Wing Box Geometry
% wing point locations [y z] (all in meters)
A = [0.025 0.016775];
B = [0.1 0.025825];
C = [0.175 0.014625];
D = [0.175 -0.008825];
E = [0.1 -0.01105];
F = [0.025 -0.007725];
wing_skin_thickness = 0.0025;
spar_thickness = 0.006;

% Member area calulcations (all in m^2)
AB = sqrt((B(1)-A(1))^2 + (B(2)-A(2))^2);
BC = sqrt((B(1)-C(1))^2 + (B(2)-C(2))^2);
DE = sqrt((D(1)-E(1))^2 + (D(2)-E(2))^2);
EF = sqrt((E(1)-F(1))^2 + (E(2)-F(2))^2);
AF = (A(2)-F(2));
BE = (B(2)-E(2));
CD = (C(2)-D(2));
lengths = [AB BC DE EF AF BE CD];
thicknesses = [ones(1,4).*wing_skin_thickness, ones(1,3).*spar_thickness];
total_member_area = sum(lengths.*thicknesses);

total_spar_cap_area = 0.001*6; 
total_cs_area = AB+BC+DE+EF+AF+BE+CD+total_spar_cap_area;

% Member centroid calculations
AB_centroid = [((A(1) + B(1)))/2, ((A(2) + B(2)))/2];
BC_centroid = [((B(1) + C(1)))/2, ((B(2) + C(2)))/2];
EF_centroid = [((E(1) + F(1)))/2, ((E(2) + F(2)))/2];
DE_centroid = [((D(1) + E(1)))/2, ((D(2) + E(2)))/2];
AF_centroid = [((F(1) + A(1)))/2, ((F(2) + A(2)))/2];
BE_centroid = [((B(1) + E(1)))/2, ((B(2) + E(2)))/2];
CD_centroid = [((C(1) + D(1)))/2, ((C(2) + D(2)))/2];

