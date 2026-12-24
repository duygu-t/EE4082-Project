function [h_hat, P] = estimate_kalmannet(y, is_pilot, pilot, a, N0, fd, net)
% KalmanNet ile kanal kestirimi. Ongoru ve duzeltme estimate_kf ile aynidir,
% fark: kazanc K formulden degil, egitilmis GRU'dan gelir. Ag N0'i bilmez.
%
% Pilotta P, ogrenilen kazanctan bulunur (proposal ref. [5]):
%   K = P_pred/(P_pred + N0)  ve  P = (1-K)*P_pred   =>   P = K*N0
% Pilottan m sembol sonra gercek kanalin korelasyonu rho = J0(2*pi*fd*m)'dir:
%   P = E|h - a^m*h_hat|^2 = 1 + (1-P0)*(a^(2m) - 2*a^m*rho)
% rho = a^m olsaydi bu, KF'deki AR(1) ifadesine esit olurdu.

N = length(y);
h_hat = zeros(N, 1);
P = zeros(N, 1);
N0p = N0 / abs(pilot)^2; % y/pilot'un gurultu varyansi

s = zeros(length(net.bu), 1); % GRU hafizasi
h_pred = 0;
dh = 0;
P0 = 1; h0 = 0; m = 0;
rho = besselj(0, 2*pi*fd*(0:N-1)); % rho(m+1): m sembol arayla korelasyon

for n = 1:N
    if is_pilot(n)
        innov = y(n)/pilot - h_pred;
        [K, s] = kalmannet_step(net, innov, dh, s);
        dh = K * innov;
        h0 = h_pred + dh;       % duzeltme (update)
        P0 = min(K * N0p, 1);   % kanal gucu 1, hata varyansi bunu gecmesin
        m = 0;
        h_hat(n) = h0;
        P(n) = P0;
    else
        m = m + 1;
        h_hat(n) = a^m * h0;    % duzeltme yok, sadece ongoru
        P(n) = 1 + (1-P0) * (a^(2*m) - 2*a^m*rho(m+1));
    end
    h_pred = a * h_hat(n);
end
end
