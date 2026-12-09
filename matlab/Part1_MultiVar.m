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
w_b11 = 0.3*2*pi; % desired closed-loop bandwith
A_11 = 1/10000; % desired low-freq distrubance attenuation
M_11 = 2.6; % desired H-inf norm

w_p11 = (s/M_11 + w_b11)/(s + w_b11*A_11);

Wp = [w_p11  0; 0 0.1]; % sensivity performance weights

w_u22 = (6e-3*s^2 + 7e-4*s + 5e-5) / (s^2 + 14e-4*s + 1e-6);
Wu = [0.01  0; 0  w_u22]; % input performance weights
Wt = []; %empty weight no restrictions given in assignment

figure;
bodemag(1/w_p11, 'b', 1/Wu(2,2), 'r', tf(1/0.1), 'b--', tf(1/0.01), 'r--', {1e-6, 1e2});
grid on;
legend('1/|w_{P11}| (bound on S_{11})', '1/|w_{u22}| (bound on KS, \tau_e)', ...
    '1/|w_{P22}| (bound on S_{22})', '1/|w_{u11}| (bound on KS, \beta)', ...
    'Location', 'best');
title('Inverse performance weights');

% Q6: generalized plant P (mixed sensitivity, no W_T)
% Create the Gen. Plant by drawing the block diagram in matlab code

% Create the plant block G
Gc = ss(G);                       % copy so we don't overwrite G's signal names
Gc.InputName  = 'u';              % u(1)=beta, u(2)=tau_e
Gc.OutputName = 'y';              % 

% now create the weight blocks Wu and Wp
Wp_blk = ss(Wp);  Wp_blk.InputName = 'v';  Wp_blk.OutputName = 'zp';
Wu_blk = ss(Wu);  Wu_blk.InputName = 'u';  Wu_blk.OutputName = 'zu';

% create the sum junction in the block diagram
Sum = sumblk('v = w + y', 2);     % v = w + G u, as in the slide

%
P = connect(Gc, Wp_blk, Wu_blk, Sum, {'w','u'}, {'zp','zu','v'});
P.StateName(6:8) = {'x_wp11','x_wu22a','x_wu22b'};
P = minreal(P)

size(P)        % 6 outputs [z1; z2; v], 4 inputs [w; u]
order(P)       % expect 5 (G) + 1 (w_p11) + 2 (w_u22) = 8 states
P_tf = minreal(zpk(P))            % 6x4 matrix of transfer functions

%% Q7: H-infinity controller and generalized Nyquist plot
[K, CL, gamma] = hinfsyn(P, 2, 2);   % 2 measurements (v), 2 controls (u)
K_tf = minreal(zpk(K))               % 2x2 matrix of transfer functions, factored form
gamma                                 % < 1 -> all weighted specs met
order(K)                              % controller states
order(P)                              % generalized plant states

figure; h = bodeplot(K);
setoptions(h, 'PhaseVisible','off', 'XLim',{[1e-5 1e4]}, 'YLim',{[-320 100]}, 'Grid','on');
title('Optimal H_\infty controller K');


L = minreal(-G*K);                             % slide convention v = w + G u  ->  L = -G K
S = feedback(eye(2), L)
KS = minreal(K*S);                 % w -> u   (u = K v, v = S w)


w   = logspace(-6, 2, 2000);
mag = @(sys) 20*log10(squeeze(abs(freqresp(sys, w))));
c   = lines(2);

figure; hold on
plot(w, mag(S(1,1)),     '-',  'Color', c(1,:), 'LineWidth', 1.5)
plot(w, mag(1/Wp(1,1)),  '--', 'Color', c(1,:))
plot(w, mag(KS(2,1)),    '-',  'Color', c(2,:), 'LineWidth', 1.5)
plot(w, mag(1/Wu(2,2)),  '--', 'Color', c(2,:))
hold off

set(gca, 'XScale', 'log')
xlim([w(1) w(end)]); ylim([-90 60])
grid on
xlabel('Frequency (rad/s)'); ylabel('Magnitude (dB)')
legend('|S_{11}|', '1/|w_{P11}|', ...
    '|KS_{21}| (w_1 \rightarrow \tau_e)', '1/|w_{u22}|', ...
    'Location', 'southeast')

% det(I + L(jw)) over frequency
w   = sort(unique([logspace(-5, 3, 4000), linspace(3.2, 3.6, 4000), linspace(0.18, 0.22, 1000)]));
Ljw = freqresp(L, w);
d   = zeros(size(w));
for k = 1:numel(w)
    d(k) = det(eye(2) + Ljw(:,:,k));
end

figure;
light_blue = [0.00 0.60 0.88];

subplot(1, 2, 1); hold on; grid on;
plot(real(d),  imag(d), 'b-', 'LineWidth', 1.5);
plot(real(d), -imag(d), '--', 'Color', light_blue, 'LineWidth', 1.4);
plot(0, 0, 'r+', 'MarkerSize', 10, 'LineWidth', 2.0);
xlabel('Re'); ylabel('Im');
title('Generalized Nyquist plot');
legend('\omega \geq 0', '\omega < 0', 'Origin (0,0)', 'Location', 'northwest');
xlim([-50, 200]); ylim([-150, 150]);

subplot(1, 2, 2); hold on; grid on;
plot(real(d),  imag(d), 'b-', 'LineWidth', 1.5);
plot(real(d), -imag(d), '--', 'Color', light_blue, 'LineWidth', 1.4);
plot(0, 0, 'r+', 'MarkerSize', 10, 'LineWidth', 2.0);
idx_arr = find(abs(d) < 3 & w > 1.5, 1, 'first');
if ~isempty(idx_arr) && idx_arr < numel(d)
    quiver(real(d(idx_arr)), imag(d(idx_arr)), ...
        real(d(idx_arr+5) - d(idx_arr)), imag(d(idx_arr+5) - d(idx_arr)), ...
        0, 'b', 'LineWidth', 1.6, 'MaxHeadSize', 2, 'HandleVisibility', 'off');
end
xlabel('Re'); ylabel('Im');
title('Zoomed around origin');
xlim([-25, 15]); ylim([-20, 20]);

% Checks
unstable_poles_K = sum(real(pole(K)) > 0)   % open-loop RHP poles of L (G is stable)
isstable(feedback(L, eye(2)))               % 1 -> closed loop internally stable

%% K_SISO
s  = tf('s');
K_SISO  = 5.5 + 1.2/s + 12*s/(0.04*s + 1);   % PI with filtered derivative

figure;
simWind(FWT, K, 'step');
hold on
simWind(FWT, K_SISO, 'step');
legend('K_{MIMO}', 'K_{SISO}')
xlim([0,600])