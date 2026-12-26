function [h_hat, P] = estimate_ls(y, is_pilot, pilot, varargin)
% LS channel estimator (sample-and-hold baseline):
% At pilots:       h_hat = y / pilot
% Between pilots:  hold last pilot estimate, P = 0
% Note: varargin keeps compatibility with legacy 5-arg calls.

N = length(y);
h_hat = zeros(N, 1);
P = zeros(N, 1);

for n = 1:N
    if is_pilot(n)
        h_hat(n) = y(n) / pilot; % pilot estimate
    else
        h_hat(n) = h_hat(n-1);   % hold until next pilot (P = 0)
    end
end
end
