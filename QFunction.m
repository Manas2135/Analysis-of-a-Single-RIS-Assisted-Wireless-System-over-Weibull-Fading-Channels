clc;
clear;
close all;

n = 64;         % RIS Elements
beta = 1;       % Shape Parameter
omega = 1;      % Scale Parameter
eta = 3.2;        % Path Loss exponent
gth_dB = 15;    % Thresthold SNR
gth = 10^(gth_dB/10);

dsr = 100;      % distance
drd = 100;
noise_dB = -94; % noise 
noise = 10.^((noise_dB - 30)/10);
Ps_dBm = -10:2:60;           % Power          
Ps = 10.^((Ps_dBm - 30)/10);

w1 = gamma(1+(1/beta));         % I order moment
w2 = gamma(1+(2/beta));         % II order moment

lambda_z= n^2*omega^(4/beta)*w1^4; 
sigma_sq = n*omega^(4/beta)*(w2^2-w1^4);

Pout = zeros(length(Ps),1);

Q = @(x) 0.5*erfc(x./sqrt(2));

for k = 1:length(Ps)

 g1 = Ps(k)/(noise*(drd^eta)*(dsr^eta));  % Average SNR
 
 a = sqrt(gth/((g1)*sigma_sq));
 b = sqrt(lambda_z / sigma_sq);

Pout(k) = 1 - ( Q(a-b) + Q(a+b) ); % Calculate the outage probability

end

figure;
semilogy(Ps_dBm,Pout,'o-', 'LineWidth', 2);
grid on;
xlabel('Transmit Power');
ylabel('Outage Probability');
title('Outage Probability VS Transmit Power');