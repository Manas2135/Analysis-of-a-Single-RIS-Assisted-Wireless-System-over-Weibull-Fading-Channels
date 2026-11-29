% Code 1: Outage probability vs transmit power, theory (CLT) vs Monte-Carlo
clc; clear; close all;

n = 64;  beta = 1;  omega = 1;  eta = 3.2;
gth = 10^(15/10);                     % threshold SNR = 15 dB
dsr = 100;  drd = 100;
noise = 10^((-94 - 30)/10);           % -94 dBm in watts
Ps_dBm = 0:2:30;
Ps = 10.^((Ps_dBm - 30)/10);
trials = 1e6;

% ---- Theory ----
w1 = gamma(1 + 1/beta);
w2 = gamma(1 + 2/beta);
mu_z     = n * omega^(2/beta) * w1^2;                 % mean of Z
sigma_sq = n * omega^(4/beta) * (w2^2 - w1^4);        % variance of Z

Q  = @(x) 0.5*erfc(x/sqrt(2));
g1 = Ps / (noise * drd^eta * dsr^eta);                % average SNR (before fading)
a  = sqrt(gth ./ (g1 * sigma_sq));
b  = mu_z / sqrt(sigma_sq);
Pout_theory = Q(b - a) - Q(a + b);                    % same as 1-(Q(a-b)+Q(a+b)), but stable

% ---- Monte-Carlo ----
Z = weibullZ(n, beta, omega, trials);                 % Z does not depend on Ps, so make it once
Pout_mc = zeros(size(Ps));
for k = 1:length(Ps)
    snr = g1(k) * Z.^2;
    Pout_mc(k) = mean(snr < gth);                     % fraction of trials in outage
end

% ---- Plot ----
figure;
semilogy(Ps_dBm, Pout_theory, 'b-', 'LineWidth', 2); hold on;
semilogy(Ps_dBm, Pout_mc, 'ro', 'LineWidth', 1.5, 'MarkerSize', 7);
grid on;
xlabel('Transmit power P_s (dBm)');
ylabel('Outage probability');
legend('Theory (CLT + Q-function)', 'Monte-Carlo', 'Location', 'southwest');
title(['N = ', num2str(n), ', \beta = ', num2str(beta), ', \gamma_{th} = 15 dB']);
