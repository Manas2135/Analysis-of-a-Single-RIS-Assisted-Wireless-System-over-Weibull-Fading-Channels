% Code 3: Outage probability vs Weibull shape parameter beta (theory + Monte-Carlo)
% Replaces beta.m and PoutVSbeta.m (they compute the same thing).
clc; clear; close all;

n = 64;  omega = 1;  eta = 3.2;
gth = 10^(15/10);
dsr = 100;  drd = 100;
noise = 10^((-94 - 30)/10);
Ps = 10^((20 - 30)/10);               % 20 dBm
g1 = Ps / (noise * drd^eta * dsr^eta);
Q  = @(x) 0.5*erfc(x/sqrt(2));
trials = 1e6;

% ---- Theory on a fine grid ----
beta_fine = 0.5:0.1:4;
Pout_theory = zeros(size(beta_fine));
for k = 1:length(beta_fine)
    beta = beta_fine(k);
    w1 = gamma(1 + 1/beta);
    w2 = gamma(1 + 2/beta);
    mu_z     = n * omega^(2/beta) * w1^2;
    sigma_sq = n * omega^(4/beta) * (w2^2 - w1^4);
    a = sqrt(gth / (g1 * sigma_sq));
    b = mu_z / sqrt(sigma_sq);
    Pout_theory(k) = Q(b - a) - Q(a + b);
end

% ---- Monte-Carlo on a coarse grid ----
beta_mc = [0.5 1 1.5 2 2.5 3];
Pout_mc = zeros(size(beta_mc));
for k = 1:length(beta_mc)
    Z = weibullZ(n, beta_mc(k), omega, trials);
    Pout_mc(k) = mean(g1 * Z.^2 < gth);
end

figure;
semilogy(beta_fine, Pout_theory, 'b-', 'LineWidth', 2); hold on;
semilogy(beta_mc, Pout_mc, 'ro', 'MarkerSize', 8, 'LineWidth', 1.5);
grid on;
xlabel('Shape parameter \beta');
ylabel('Outage probability');
legend('Theory', 'Monte-Carlo', 'Location', 'northeast');
title('Outage probability vs \beta (P_s = 20 dBm, N = 64)');
% Note: Monte-Carlo points with 0 outage events do not appear on a log axis.
% With 1e6 trials the smallest probability we can see is about 1e-6.
