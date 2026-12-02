clear; clc; close all;
script_dir = fileparts(mfilename('fullpath'));
addpath(fullfile(script_dir, 'functions'));
load(fullfile(script_dir, 'data', 'Assignment_Data_SC42145_2026.mat'));

G = FWT(:, 1:2);          % 2x2 plant: inputs [beta; tau_e], outputs [omega_r; z]

% Q1: RGA at w = 0 and w = 0.3 * 2 * pi rad/s
G0 = evalfr(G, 0);
RGA_0 = G0 .* inv(G0).'

wb = 0.3 * 2 * pi;        % 1.8850 rad/s
G_wb = evalfr(G, 1j*wb);
RGA_wb = G_wb .* inv(G_wb).'
abs_RGA_wb = abs(RGA_wb)

% Q2: MIMO poles and zeros
p_mimo = pole(G)
z_mimo = tzero(G)

% Q2: MIMO pole-zero map
figure;
pzmap(G);
grid on;
title('Pole-zero map of G (MIMO: poles and transmission zeros)');

% ----------------------------------------------------------
% Q3: H-infinity loop-shaping controller
% ----------------------------------------------------------
% design W_p 

s = tf('s')
w_b11 = 0.3; % desired closed-loop bandwith
A_11 = 1/1000; % desired low-freq distrubance attenuation
M_11 = 2.6; % desired H-inf norm

w_p11 = (s/M_11 + w_b11)/(s + w_b11*A_11);

Wp = [w_p11  0; 0 0.1]; %sensivity weights

w_u22 = (6e-3*s^2 + 7e-4*s + 5e-5) / (s^2 + 14e-4*s + 1e-6);
Wu = [0.01  0; 0  w_u22]; % 
Wt = [] %empty weight no restrictions given in assignment

