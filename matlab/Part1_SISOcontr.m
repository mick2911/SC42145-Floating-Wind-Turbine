clear; clc; close all;
root = fileparts(mfilename('fullpath'));          % ...\SC42145-Floating-Wind-Turbine\matlab
addpath(fullfile(root, 'functions'));
load(fullfile(root, 'data', 'Assignment_Data_SC42145_2026.mat'));  % A, B, C, D, FWT, Wind_Data

%% Make the system SISO with controlling for beta to omega_r with disturbance V
G_siso  = -FWT(1, 1);   % -beta -> omega_r (phase starts at 360 deg)
Gd_siso =  FWT(1, 3);   % V     -> omega_r

% Q1.1: Poles, zeros, damping
p = pole(G_siso);
z = zero(G_siso);
damp(G_siso)

% Break frequencies for visual markers
wp = unique(abs(p));
wz = unique(abs(z));

% Bode plot
w = logspace(-3, 2, 2000);
[mag, phase] = bode(G_siso, w);
mag = squeeze(mag);
phase = squeeze(phase);
if phase(1) < 180
    phase = phase + 360;   % start at 360 deg per assignment convention
end

figure('Color', 'w');
subplot(2, 1, 1);
semilogx(w, 20*log10(mag), 'b', 'LineWidth', 1.6); hold on;
hp = xline(wp, '--r');
hz = xline(wz, ':k');
grid on;
ylabel('Magnitude (dB)');
title('Open-Loop Bode of -G_{11}(s)');
legend([hp(1), hz(1)], {'Pole \omega_n', 'Zero \omega_n'}, 'Location', 'best');

subplot(2, 1, 2);
semilogx(w, phase, 'Color', [0.85 0.33 0.10], 'LineWidth', 1.6); hold on;
xline(wp, '--r');
xline(wz, ':k');
grid on;
yticks(-90:90:360);
ylim([-120 390]);
ylabel('Phase (deg)');
xlabel('Frequency (rad/s)');

% Pole-zero map
figure('Color', 'w');
plot(real(p), imag(p), 'xr', 'MarkerSize', 10, 'LineWidth', 1.8); hold on;
plot(real(z), imag(z), 'ob', 'MarkerSize', 9, 'LineWidth', 1.8);
xline(0, 'k-');
yline(0, 'k-');
grid on;
xlabel('Real Axis (s^{-1})');
ylabel('Imaginary Axis (s^{-1})');
title('Pole-Zero Map of -G_{11}(s)');
legend('Poles', 'Zeros', 'Location', 'best');

%% Q1.2: PID controller, loop transfer function, sensitivity functions
s  = tf('s');
Kp = 4.8;          % proportional gain (tune)
Ki = 1.2;        % integral gain (tune)
Kd = 12;        % derivative gain (tune)
Tf = 0.25;       % derivative filter time constant (makes K proper)
K  = Kp + Ki/s + Kd*s/(Tf*s + 1);   % PI with filtered derivative

L = minreal(G_siso * K);   % loop transfer function (cancels exact pole-zero pairs)
S = feedback(1, L);         % sensitivity:               S = 1/(1+L)
T = feedback(L, 1);         % complementary sensitivity: T = L/(1+L)

%% Bode plots of L, S, T
figure; bode(L); grid on; title('Bode of L(s) = G(s)K(s)');
figure; bode(S); grid on; title('Bode of S(s) = 1/(1+L(s))');
figure; bode(T); grid on; title('Bode of T(s) = L(s)/(1+L(s))');

%% Stability margins of L
figure; margin(L); grid on;            % Bode with GM, PM and crossovers marked
[Gm, Pm, Wcg, Wcp] = margin(L);        % Wcg: phase crossover, Wcp: gain crossover
GmdB = 20*log10(Gm);
allmargin(L)                           % all crossovers, delay margin, closed-loop stability flag

%% Crossover and bandwidth frequencies
w = logspace(-3, 2, 5000);             % rad/s
[magL, phL] = bode(L, w);
magL = 20*log10(squeeze(magL));  phL = squeeze(phL);
magS = 20*log10(squeeze(bode(S, w)));
magT = 20*log10(squeeze(bode(T, w)));

lvl    = 20*log10(1/sqrt(2));          % -3 dB
logint = @(i, m, l) 10.^interp1(m(i:i+1), log10(w(i:i+1)), l);   % interpolate crossing in log-frequency

wc  = Wcp;                                                          % |L| = 1
iB  = find(magS(1:end-1) <  lvl & magS(2:end) >= lvl, 1, 'first');  % |S| first crosses -3 dB from below
iBT = find(magT(1:end-1) >= lvl & magT(2:end) <  lvl, 1, 'last');   % |T| last crosses -3 dB from above
wB  = NaN;  if ~isempty(iB),  wB  = logint(iB,  magS, lvl); end
wBT = NaN;  if ~isempty(iBT), wBT = logint(iBT, magT, lvl); end

fprintf('Gain margin  : %.2f dB at w180 = %.3f rad/s\n', GmdB, Wcg);
fprintf('Phase margin : %.2f deg at wc = %.3f rad/s\n', Pm, wc);
fprintf('Bandwidth wB  (|S| = -3 dB) : %.3f rad/s\n', wB);
fprintf('Bandwidth wBT (|T| = -3 dB) : %.3f rad/s\n', wBT);

%% L, S, T plot with crossover, bandwidths and margins
figure;

% --- Magnitude ---
ax1 = subplot(2,1,1); hold on; grid on;
plot(w, magL, 'LineWidth', 1.2);
plot(w, magS, 'LineWidth', 1.2);
plot(w, magT, 'LineWidth', 1.2);
set(ax1, 'XScale', 'log');
yline(0,   'k-',  'HandleVisibility', 'off');
yline(lvl, 'k:',  '-3 dB', 'HandleVisibility', 'off');
if isfinite(wc),  xline(wc,  '--', sprintf('\\omega_c = %.3f',    wc),  'HandleVisibility', 'off'); end
if isfinite(wB),  xline(wB,  '-.', sprintf('\\omega_B = %.3f',    wB),  'HandleVisibility', 'off'); end
if isfinite(wBT), xline(wBT, ':',  sprintf('\\omega_{BT} = %.3f', wBT), 'HandleVisibility', 'off'); end
if isfinite(Wcg)                                    % gain margin: distance from |L| to 0 dB at w180
    plot([Wcg Wcg], [-GmdB 0], 'k-', 'LineWidth', 2, 'HandleVisibility', 'off');
    text(Wcg, -GmdB/2, sprintf('  GM = %.1f dB', GmdB));
end
ylabel('Magnitude (dB)');
legend('L', 'S', 'T', 'Location', 'best');

% --- Phase of L ---
ax2 = subplot(2,1,2); hold on; grid on;
plot(w, phL, 'LineWidth', 1.2);
set(ax2, 'XScale', 'log');
if isfinite(wc)                                     % phase margin: distance from -180 deg at wc
    phc = interp1(log10(w), phL, log10(wc));
    ref = phc - Pm;                                 % the -180 deg line (mod 360) that the PM refers to
    yline(ref, 'k:', sprintf('%.0f°', ref), 'HandleVisibility', 'off');
    xline(wc, '--', 'HandleVisibility', 'off');
    plot([wc wc], [ref phc], 'k-', 'LineWidth', 2, 'HandleVisibility', 'off');
    text(wc, (ref + phc)/2, sprintf('  PM = %.1f°', Pm));
end
if isfinite(Wcg), xline(Wcg, '-.', '\omega_{180}', 'HandleVisibility', 'off'); end
xlabel('Frequency (rad/s)'); ylabel('Phase of L (deg)');
legend('L', 'Location', 'best');

linkaxes([ax1 ax2], 'x');
sgtitle(sprintf('GM = %.1f dB,  PM = %.1f°,  \\omega_c = %.3f,  \\omega_B = %.3f,  \\omega_{BT} = %.3f rad/s', ...
    GmdB, Pm, wc, wB, wBT));

simWind(FWT, K, 'step')
