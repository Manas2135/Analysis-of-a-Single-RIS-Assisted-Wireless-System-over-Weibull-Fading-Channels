% Code 6: Energy efficiency vs number of RIS elements
% EE = achievable rate / total consumed power   (bits/s/Hz per watt)
% The power values below are ASSUMED placeholders. Replace them with the values
% used in your reference papers [4] and [5] before putting results in the report.
clc; clear; close all;

beta = 1;  omega = 1;  eta = 3.2;
dsr = 100;  drd = 100;
noise = 10^((-94 - 30)/10);
Ps = 10^((20 - 30)/10);               % 20 dBm transmit power
g1 = Ps / (noise * drd^eta * dsr^eta);

P_static = 10^((9  - 30)/10) + 10^((10 - 30)/10);   % source + destination circuit power (W), assumed
P_elem   = 10^((10 - 30)/10);                       % power per RIS element (W), assumed
N_list   = [8 16 32 64 128 256 512];
trials   = 1e5;

C  = zeros(size(N_list));
EE = zeros(size(N_list));
for i = 1:length(N_list)
    n = N_list(i);
    Z = weibullZ(n, beta, omega, trials);
    C(i)  = mean(log2(1 + g1 * Z.^2));              % ergodic rate
    P_tot = Ps + P_static + n * P_elem;             % total power
    EE(i) = C(i) / P_tot;
end

figure;
subplot(1,2,1);
plot(N_list, C, 'bo-', 'LineWidth', 2); grid on;
xlabel('Number of RIS elements N'); ylabel('Rate (bits/s/Hz)');
title('Rate vs N');
subplot(1,2,2);
plot(N_list, EE, 'rs-', 'LineWidth', 2); grid on;
xlabel('Number of RIS elements N'); ylabel('EE (bits/s/Hz/W)');
title('Energy efficiency vs N');
