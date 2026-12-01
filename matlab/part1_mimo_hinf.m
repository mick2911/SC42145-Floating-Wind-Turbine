function [RGA0, RGA06pi, RGA06piMagnitude] = part1_mimo_hinf()
script_dir = fileparts(mfilename('fullpath'));
data = load(fullfile(script_dir, 'data', 'Assignment_Data_SC42145_2026.mat'), 'FWT');
G = data.FWT(:, 1:2);

assert(size(G, 1) == size(G, 2), 'G must be square to compute the RGA.');

w0 = 0;
w1 = 0.6 * pi;

G0 = evalfr(G, 1i * w0);
G1 = evalfr(G, 1i * w1);

RGA0 = G0 .* inv(G0).';
RGA06pi = G1 .* inv(G1).';
RGA06piMagnitude = abs(RGA06pi);

fprintf('--- RGA at w = 0 rad/s ---\n');
disp(RGA0);
fprintf('--- RGA at w = 0.6*pi (%.4f rad/s) ---\n', w1);
disp(RGA06pi);
fprintf('--- Magnitude of RGA at w = 0.6*pi ---\n');
disp(RGA06piMagnitude);
end