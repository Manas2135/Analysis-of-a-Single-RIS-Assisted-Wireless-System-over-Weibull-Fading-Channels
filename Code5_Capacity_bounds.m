% Code 5: Ergodic capacity vs transmit power: simulated value with Jensen bounds
clc; clear; close all;

n = 64;  beta = 1;  omega = 1;  eta = 3.2;
dsr = 100;  drd = 100;
noise = 10^((-94 - 30)/10);
Ps_dBm = 0:5:40;
Ps = 10.^((Ps_dBm - 30)/10);
trials = 5e5;

g1 = Ps / (noise * drd^eta * dsr^eta);
w1 = gamma(1 + 1/beta);
w2 = gamma(1 + 2/beta);
mu_z     = n * omega^(2/beta) * w1^2;
sigma_sq = n * omega^(4/beta) * (w2^2 - w1^4);

% Upper bound (Jensen, log is concave):  C <= log2(1 + E[snr]),  E[Z^2] = mu^2 + sigma^2
C_upper = log2(1 + g1 * (mu_z^2 + sigma_sq));

% Simulation
Z = weibullZ(n, beta, omega, trials);
C_sim   = zeros(size(Ps));
C_lower = zeros(size(Ps));
for k = 1:length(Ps)
    snr = g1(k) * Z.^2;
    C_sim(k)   = mean(log2(1 + snr));
    % Lower bound (Jensen, ln(1+e^x) is convex):  C >= log2(1 + exp(E[ln snr]))
    C_lower(k) = log2(1 + exp(mean(log(snr))));
end

figure;
plot(Ps_dBm, C_upper, 'b--', 'LineWidth', 2); hold on;
plot(Ps_dBm, C_sim,   'ko-', 'LineWidth', 2);
plot(Ps_dBm, C_lower, 'r--', 'LineWidth', 2);
grid on;
xlabel('Transmit power P_s (dBm)');
ylabel('Ergodic capacity (bits/s/Hz)');
legend('Upper bound', 'Simulated', 'Lower bound', 'Location', 'northwest');
title(['Ergodic capacity, N = ', num2str(n), ', \beta = ', num2str(beta)]);
% NOTE: this lower bound is the common geometric-mean form. Check which lower bound
% your base paper [5] uses and switch to that one if it differs.
