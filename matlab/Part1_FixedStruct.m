clear; clc; close all;
script_dir = fileparts(mfilename('fullpath'));
addpath(fullfile(script_dir, 'functions'));
load(fullfile(script_dir, 'data', 'Assignment_Data_SC42145_2026.mat'));

G = FWT(:, 1:2);          % 2x2 plant: inputs [beta; tau_e], outputs [omega_r; z]
Gmin = minreal(G);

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
P

size(P)        % 6 outputs [z1; z2; v], 4 inputs [w; u]
order(P)       % expect 5 (G) + 1 (w_p11) + 2 (w_u22) = 8 states

%% Fixed-structure MIMO controller (hinfstruct)
s = tf('s');

% Tunable parameters (initial value 1)
Kp1 = realp('Kp1', 1);  Ki1 = realp('Ki1', 1);
Kd1 = realp('Kd1', 1);  Tf1 = realp('Tf1', 1);  Tf1.Minimum = 1e-3;
Kp3 = realp('Kp3', 1);  Kd3 = realp('Kd3', 1);
Tf3 = realp('Tf3', 1);  Tf3.Minimum = 1e-3;
Tw3 = realp('Tw3', 1);  Tw3.Minimum = 1e-3;

C_struct1 = Kp1 + Ki1/s + (Kd1*s)/(Tf1*s + 1);                  % Omega -> beta
C_struct3 = (s/(Tw3*s + 1)) * (Kp3 + (Kd3*s)/(Tf3*s + 1));      % Omega -> tau_e (washout + PD)

K_struct = [C_struct1  0;
            C_struct3  0];   

% Closed loop from w to [z1; z2] with the tunable controller inside
Wp_con = Wp;           Wp_con.u = 'v';   Wp_con.y = 'z1';
Wu_con = Wu;           Wu_con.u = 'u';   Wu_con.y = 'z2';
G_con  = FWT(:,1:2);   G_con.u  = 'u';   G_con.y  = 'y_nom';
K_con  = K_struct;     K_con.u  = 'v';   K_con.y  = 'u';

Sum_con    = sumblk('v = y_nom + w', 2);
P_con_hinf = connect(G_con, Wp_con, Wu_con, K_con, Sum_con, {'w'}, {'z1','z2'});

% Structured H-infinity synthesis
rng(0);
opt = hinfstructOptions('Display', 'final', 'RandomStart', 20);
[N_mimo_struct, gam] = hinfstruct(P_con_hinf, opt);
gam

% Extract tuned gains
Kp1 = N_mimo_struct.Blocks.Kp1.Value;
Ki1 = N_mimo_struct.Blocks.Ki1.Value;
Kd1 = N_mimo_struct.Blocks.Kd1.Value;
Tf1 = N_mimo_struct.Blocks.Tf1.Value;
Kp3 = N_mimo_struct.Blocks.Kp3.Value;
Kd3 = N_mimo_struct.Blocks.Kd3.Value;
Tf3 = N_mimo_struct.Blocks.Tf3.Value;
Tw3 = N_mimo_struct.Blocks.Tw3.Value;
table(Kp1, Ki1, Kd1, Tf1, Kp3, Kd3, Tf3, Tw3)

K_mimo_struct = [Kp1 + Ki1/s + (Kd1*s)/(Tf1*s + 1),                 0;
                 (s/(Tw3*s + 1)) * (Kp3 + (Kd3*s)/(Tf3*s + 1)),     0];
K_mimo_struct

%% Q3.2: Inspect full-order H_inf controller channels and peak gains
[K_hinf, ~, ~] = hinfsyn(P, 2, 2);   % optimal H_inf controller from Part 1.2
K_hinf_peak = [getPeakGain(K_hinf(1,1)), getPeakGain(K_hinf(1,2)); ...
               getPeakGain(K_hinf(2,1)), getPeakGain(K_hinf(2,2))]   % peak |K_ij(jw)| per channel

figure; tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile; bodemag(K_hinf(1,1), {1e-4, 1e2}); grid on; title('K_{11} (\omega_r \rightarrow \beta)'); ylim([10 105]);
nexttile; bodemag(K_hinf(1,2), {1e-4, 1e2}); grid on; title('K_{12} (z \rightarrow \beta)');        ylim([-320 -200]);
nexttile; bodemag(K_hinf(2,1), {1e-4, 1e2}); grid on; title('K_{21} (\omega_r \rightarrow \tau_e)'); ylim([10 105]);
nexttile; bodemag(K_hinf(2,2), {1e-4, 1e2}); grid on; title('K_{22} (z \rightarrow \tau_e)');        ylim([-320 -200]);


%% Q3.2: Compare structured MIMO controller with full-order H_inf controller
w = {1e-4, 1e2};
figure; tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
bodemag(K_hinf(1,1), 'bl--', K_mimo_struct(1,1), 'r-', w); grid on;
title('K_{11} (\omega_r \rightarrow \beta)');
legend('H_\infty full-order', 'Structured (PID)', 'Location', 'best');

nexttile;
bodemag(K_hinf(2,1), 'b--', K_mimo_struct(2,1), 'r-', w); grid on;
title('K_{21} (\omega_r \rightarrow \tau_e)');
legend('H_\infty full-order', 'Structured (PID + washout)', 'Location', 'best');


%% Q3.4: Step wind disturbance comparison (Full H_inf vs. Fixed-structure)
% Closed-loop interconnection from wind V to [omega_r; z; beta; tau_e] via LFT
P_wind = [eye(2), zeros(2); zeros(2), eye(2); eye(2), zeros(2)] * [FWT(:, [3 1 2]); zeros(2,1), eye(2)];
t_step = linspace(0, 200, 4000);                        % 200 s window shows transient and settling clearly
y_hinf   = step(lft(P_wind, K_hinf),        t_step);    % Full H_inf response
y_struct = step(lft(P_wind, K_mimo_struct), t_step);    % Fixed-structure response

ts_hinf   = t_step(find(abs(y_hinf(:,1))   > 0.01, 1, 'last'))   % settling time (|omega_r| <= 0.01 rad/s)
ts_struct = t_step(find(abs(y_struct(:,1)) > 0.01, 1, 'last'))

ylabs = {'\omega_r (rad/s)', 'z (m)', '\beta (deg)', '\tau_e (Nm)'};
figure; tiledlayout(4, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
for i = 1:4
    nexttile; hold on; grid on;
    plot(t_step, y_hinf(:,i),   'r-',  'LineWidth', 1.4);
    plot(t_step, y_struct(:,i), 'b--', 'LineWidth', 1.4);
    ylabel(ylabs{i});
    if i == 1
        yline([0.01, -0.01], 'k:', 'HandleVisibility', 'off');   % +-0.01 rad/s settling band
        legend('Full H_\infty (Q2)', 'Fixed-structure (Q3)', 'Location', 'northeast');
    end
end
xlabel('Time (s)');

%% Q3.5: Sensitivity S and Complementary Sensitivity T comparison
L_hinf   = minreal(-G * K_hinf);          % open-loop transfer (Full H_inf)
S_hinf   = feedback(eye(2), L_hinf);      % S = (I + L)^(-1)
T_hinf   = feedback(L_hinf, eye(2));      % T = L(I + L)^(-1)

L_struct = minreal(-G * K_mimo_struct);   % open-loop transfer (Fixed-structure)
S_struct = feedback(eye(2), L_struct);
T_struct = feedback(L_struct, eye(2));

% Print peak norms
ST_norms = table([norm(S_hinf,inf); norm(S_struct,inf)], ...
                 [norm(T_hinf,inf); norm(T_struct,inf)], ...
    'VariableNames', {'norm_S', 'norm_T'}, 'RowNames', {'Full_Hinf', 'Fixed_struct'})

w_st   = logspace(-5, 2, 2000);
sv_S_h = 20*log10(sigma(S_hinf,   w_st));   sv_T_h = 20*log10(sigma(T_hinf,   w_st));
sv_S_s = 20*log10(sigma(S_struct, w_st));   sv_T_s = 20*log10(sigma(T_struct, w_st));

figure; tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

% Top: Sensitivity (singular values)
nexttile; hold on; grid on; set(gca, 'XScale', 'log');
plot(w_st, sv_S_h(1,:), 'r-',  'LineWidth', 1.5);
plot(w_st, sv_S_h(2,:), 'r:',  'LineWidth', 1.3);
plot(w_st, sv_S_s(1,:), 'b--', 'LineWidth', 1.5);
plot(w_st, sv_S_s(2,:), 'b-.', 'LineWidth', 1.3);
xlim([w_st(1), w_st(end)]); ylim([-100, 15]); ylabel('Singular values (dB)');
title('Sensitivity S(j\omega)');
legend('\sigma_{max}(S) Full H_\infty', '\sigma_{min}(S) Full H_\infty', ...
       '\sigma_{max}(S) Fixed-struct',  '\sigma_{min}(S) Fixed-struct', 'Location', 'southeast');

% Bottom: Complementary sensitivity
nexttile; hold on; grid on; set(gca, 'XScale', 'log');
plot(w_st, sv_T_h(1,:), 'r-',  'LineWidth', 1.5);
plot(w_st, sv_T_s(1,:), 'b--', 'LineWidth', 1.5);
xlim([w_st(1), w_st(end)]); ylim([-60, 15]);
xlabel('Frequency (rad/s)'); ylabel('Singular values (dB)');
title('Complementary Sensitivity T(j\omega)');
legend('\sigma_{max}(T) Full H_\infty', '\sigma_{max}(T) Fixed-struct', 'Location', 'southwest');