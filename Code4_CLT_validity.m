% Code 4: Is the Gaussian (CLT) approximation of Z good?
% Compare the simulated histogram of Z with the Gaussian curve used in theory.
clc; clear; close all;

omega  = 1;
trials = 2e5;
cases  = [4 0.5;  64 0.5;  4 2;  64 2];     % each row = [N beta]

figure;
for i = 1:size(cases,1)
    n = cases(i,1);  beta = cases(i,2);

    w1 = gamma(1 + 1/beta);
    w2 = gamma(1 + 2/beta);
    mu_z     = n * omega^(2/beta) * w1^2;
    sigma_sq = n * omega^(4/beta) * (w2^2 - w1^4);

    Z = weibullZ(n, beta, omega, trials);

    z = linspace(min(Z), max(Z), 300);
    gauss = exp(-(z - mu_z).^2 / (2*sigma_sq)) / sqrt(2*pi*sigma_sq);

    subplot(2,2,i);
    histogram(Z, 60, 'Normalization', 'pdf'); hold on;
    plot(z, gauss, 'r-', 'LineWidth', 2);
    grid on;
    xlabel('Z'); ylabel('PDF');
    title(['N = ', num2str(n), ', \beta = ', num2str(beta)]);
    legend('Simulated', 'Gaussian (CLT)');
end
% Expectation: the match is good for N = 64 and gets worse for small N and small beta,
% because the Weibull products are heavily skewed there.
