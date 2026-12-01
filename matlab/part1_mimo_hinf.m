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