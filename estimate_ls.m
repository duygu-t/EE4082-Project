function [h_hat, P] = estimate_ls(y, is_pilot, pilot, a, N0)
% LS kanal kestirimi: sadece en son pilotu kullanir
% Pilotta:         h_hat = y/pilot,     P = N0/|pilot|^2
% Pilotlar arasi:  h_hat = a*h_hat,     P = |a|^2*P + (1-|a|^2)   (AR(1) ongorusu)
% P, AR(1) modeline gore hesaplanan hata varyansidir (kanal gucu 1 kabul edilir).
% Ilk sembol pilot olmalidir (insert_pilots bunu saglar).

N = length(y);
h_hat = zeros(N, 1);
P = zeros(N, 1);
Q = 1 - abs(a)^2; % surec gurultusu varyansi, kanal gucu 1 kalsin diye

for n = 1:N
    if is_pilot(n)
        h_hat(n) = y(n) / pilot;
        P(n) = N0 / abs(pilot)^2;
    else
        h_hat(n) = a * h_hat(n-1);
        P(n) = abs(a)^2 * P(n-1) + Q;
    end
end
end
