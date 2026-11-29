clc;
clear;
close all;


n = 64;             %  RIS elements
omega = 1;          % Scale Parameter
eta = 3.2;          % Path Loss exponent
gth_dB = 15;        % Threshold SNR 
gth = 10^(gth_dB/10);

dsr = 100;          % distance 
drd = 100;          % distance 
noise_dB = -94;     % noise 
noise = 10.^((noise_dB - 30)/10);


Ps_dBm = 20;           
Ps = 10.^((Ps_dBm - 30)/10);


beta_range = 0.5:0.1:4;
Pout_beta = zeros(length(beta_range), 1);
Q_func = @(x) 0.5*erfc(x./sqrt(2)); % Gaussian Q-function

for k = 1:length(beta_range)
    beta = beta_range(k);
    
    % I and II order moments of the Weibull channel
    w1 = gamma(1+(1/beta));         
    w2 = gamma(1+(2/beta));         

    lambda_z= n^2*omega^(4/beta)*w1^4;
    sigma_sq = n * (omega^(4/beta)) * (w2^2 - w1^4);
    
    % Average transmit SNR including path loss [cite: 79, 728]
    g1 = Ps / (noise * (drd^eta) * (dsr^eta));  
    
    
    a = sqrt(gth / (g1 * sigma_sq)); 
    b = sqrt(lambda_z / sigma_sq);
    
    % Outage Probability closed-form expression [cite: 226, 876]
    Pout_beta(k) = 1 - ( Q_func(a-b) + Q_func(a+b) ); 
end


Pout_beta = abs(Pout_beta); % Ensure non-negative
Pout_beta(Pout_beta > 1) = 1; % Cap at 100% probability

figure;
semilogy(beta_range, Pout_beta, 'b-o', 'LineWidth', 2, 'MarkerSize', 4);
grid on;
xlabel('Shape Parameter (\beta)');
ylabel('Outage Probability');
title(['Outage Probability vs \beta (Ps = ', num2str(Ps_dBm), ' dBm, N = ', num2str(n), ')']);