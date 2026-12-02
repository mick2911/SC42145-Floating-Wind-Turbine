clear; clc; close all;
script_dir = fileparts(mfilename('fullpath'));
addpath(fullfile(script_dir, 'functions'));
load(fullfile(script_dir, 'data', 'Assignment_Data_SC42145_2026.mat'));

% ---------------------------
% MIMO system familiarization 

G = FWT(:, 1:2);          % 2x2 plant: inputs [beta; tau_e], outputs [omega_r; z]
Gmin = minreal(G);
order(G), order(Gmin); 

% state-space realization and transfer matrix
G = ss(G);                 % make sure it is ss (no-op if it already is)
[A, B, C, D] = ssdata(G)   % or G.A, G.B, G.C, G.D
n_states = size(A,1)

% Signal and state names, if the data file includes them
G.InputName, G.OutputName, G.StateName

% Transfer matrix G(s)
G_tf  = tf(G)              % polynomial form, one entry per I/O pair
G_zpk = zpk(G)             % factored form: zeros, poles, gain per entry


% -------------------------------------------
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

% design W_p 

s = tf('s')
w_b11 = 0.3; % desired closed-loop bandwith
A_11 = 1/1000; % desired low-freq distrubance attenuation
M_11 = 2.6; % desired H-inf norm

w_p11 = (s/M_11 + w_b11)/(s + w_b11*A_11);

Wp = [w_p11  0; 0 0.1]; % sensivity performance weights

w_u22 = (6e-3*s^2 + 7e-4*s + 5e-5) / (s^2 + 14e-4*s + 1e-6);
Wu = [0.01  0; 0  w_u22]; % input performance weights
Wt = []; %empty weight no restrictions given in assignment

% Q6: generalized plant P (mixed sensitivity, no W_T)
Gc = ss(G);                       % copy so we don't overwrite G's signal names
Gc.InputName  = 'u';              % u(1)=beta, u(2)=tau_e
Gc.OutputName = 'y';

Wp_blk = ss(Wp);  Wp_blk.InputName = 'v';  Wp_blk.OutputName = 'z1';
Wu_blk = ss(Wu);  Wu_blk.InputName = 'u';  Wu_blk.OutputName = 'z2';

Sum = sumblk('v = w + y', 2);     % v = w + G u, as in the slide

P = connect(Gc, Wp_blk, Wu_blk, Sum, {'w','u'}, {'z1','z2','v'});
P

size(P)        % 6 outputs [z1; z2; v], 4 inputs [w; u]
order(P)       % expect 5 (G) + 1 (w_p11) + 2 (w_u22) = 8 states

[K, CL, gamma, info] = hinfsyn(P, 2, 2);   % 2 measurements (v), 2 controls (u)

