% Code 2: Effect of number of RIS elements N on outage probability
clc; clear; close all;

beta = 1;  omega = 1;  eta = 3.2;
gth = 10^(15/10);
dsr = 100;  drd = 100;
noise = 10^((-94 - 30)/10);
Ps_dBm = 0:2:30;
Ps = 10.^((Ps_dBm - 30)/10);
N_list = [16 32 64 128];
trials = 5e5;

Q  = @(x) 0.5*erfc(x/sqrt(2));
g1 = Ps / (noise * drd^eta * dsr^eta);
w1 = gamma(1 + 1/beta);
w2 = gamma(1 + 2/beta);
col = lines(length(N_list));

figure; hold on;
for i = 1:length(N_list)
    n = N_list(i);

    mu_z     = n * omega^(2/beta) * w1^2;
    sigma_sq = n * omega^(4/beta) * (w2^2 - w1^4);
    a = sqrt(gth ./ (g1 * sigma_sq));
    b = mu_z / sqrt(sigma_sq);
    Pout_theory = Q(b - a) - Q(a + b);

    Z = weibullZ(n, beta, omega, trials);
    Pout_mc = zeros(size(Ps));
    for k = 1:length(Ps)
        Pout_mc(k) = mean(g1(k) * Z.^2 < gth);
    end

    semilogy(Ps_dBm, Pout_theory, '-', 'Color', col(i,:), 'LineWidth', 2);
    semilogy(Ps_dBm, Pout_mc, 'o', 'Color', col(i,:), 'MarkerSize', 7);
end
set(gca, 'YScale', 'log'); grid on;
xlabel('Transmit power P_s (dBm)');
ylabel('Outage probability');
title('Outage probability for different N (lines: theory, markers: simulation)');
legend_text = {};
for i = 1:length(N_list)
    legend_text{end+1} = ['N = ', num2str(N_list(i)), ' theory'];
    legend_text{end+1} = ['N = ', num2str(N_list(i)), ' sim'];
end
legend(legend_text, 'Location', 'southwest');
