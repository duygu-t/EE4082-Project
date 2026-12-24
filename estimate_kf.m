function [h_hat, P] = estimate_kf(y, is_pilot, pilot, a, N0)
% Kalman filtresi ile kanal kestirimi, AR(1) modeli: h(n) = a*h(n-1) + u(n)
% Her sembolde ongoru, sadece pilotlarda duzeltme yapilir (Eq. (2)).
% P, AR(1) modeline gore hesaplanan hata varyansidir.

N = length(y);
h_hat = zeros(N, 1);
P = zeros(N, 1);
Q = 1 - abs(a)^2; % surec gurultusu varyansi, kanal gucu 1 kalsin diye

h_pred = 0; % ilk pilottan once kanal bilinmiyor: ortalama 0, varyans 1
P_pred = 1;

for n = 1:N
    if is_pilot(n)
        % duzeltme (update)
        Kn = P_pred * conj(pilot) / (abs(pilot)^2 * P_pred + N0); % Kalman kazanci
        h_hat(n) = h_pred + Kn * (y(n) - pilot * h_pred);
        P(n) = real((1 - Kn * pilot) * P_pred);
    else
        h_hat(n) = h_pred;
        P(n) = P_pred;
    end

    % bir sonraki sembol icin ongoru (predict)
    h_pred = a * h_hat(n);
    P_pred = abs(a)^2 * P(n) + Q;
end
end
