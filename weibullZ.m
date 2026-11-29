function Z = weibullZ(n, beta, omega, trials)
% Helper used by all scripts.
% Simulates Z = sum of n products |g_i|*|h_i| for 'trials' channel realisations.
% g_i and h_i are independent Weibull(beta, omega) amplitudes.
% Weibull sample from a uniform random number U:  x = lam * (-ln U)^(1/beta)
% with lam = omega^(1/beta), which matches E[x^k] = omega^(k/beta)*Gamma(1+k/beta).

lam = omega^(1/beta);
Z = zeros(trials,1);
block = 1e5;                          % generate in blocks to save memory

for s = 1:block:trials
    m = min(block, trials - s + 1);
    g = lam * (-log(rand(m,n))).^(1/beta);   % RIS -> D channel amplitudes
    h = lam * (-log(rand(m,n))).^(1/beta);   % S -> RIS channel amplitudes
    Z(s:s+m-1) = sum(g.*h, 2);               % perfect phase alignment: amplitudes just add
end
end
