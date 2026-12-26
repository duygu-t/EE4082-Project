clear; clc; close all;

% -------------------------------------------------------------------------
% Rayleigh kanal (J0) + pilot + kanal kestirimi testi
%
% Known CSI, LS ve iki Kalman filtresinin (KF) kodlu BER ve NMSE degerlerini tek
% bir Doppler hizi ve tek bir pilot araligi icin karsilastirir.
% Butun alicilar ayni cerceveyi (ayni bitler, kanal ve gurultu) kullanir ve
% hepsi pilot enerjisini oder; egriler arasindaki fark sadece kestirimdendir.
%
% Iki KF ayni filtredir, sadece AR(1) katsayisi a farklidir:
%   KF (1 sembol): a = J0(2*pi*fd), proposal'daki secim. J0 kanalinda Q = 1-a^2
%                  cok kucuk kalir, filtre ongorusune fazla guvenip geriden gelir.
%   KF (Np)      : a^Np = J0(2*pi*fd*Np), korelasyon bir pilot araliginda eslenir.
% -------------------------------------------------------------------------

parameters;

trellis = poly2trellis(K, gen); % durum gecis tablosu
fd = fd_list(2); % Doppler hizi
Np = Np_list(2); % pilot araligi
a = besselj(0, 2*pi*fd); % AR(1) katsayisi, 1 sembollik korelasyondan (proposal)
a_Np = besselj(0, 2*pi*fd*Np)^(1/Np); % AR(1) katsayisi, pilot araligindaki korelasyondan

names = {'Known CSI', 'LS', 'KF (1 sembol)', 'KF (Np)'};
nRx = length(names);
ber = zeros(nRx, length(EbN0_list));
nmse = zeros(nRx, length(EbN0_list)); % veri sembollerinde olculen NMSE
P_avg = zeros(nRx, length(EbN0_list)); % kestiricinin bildirdigi ortalama P

for i = 1:length(EbN0_list)
    ebn0 = 10^(EbN0_list(i)/10); % dB to lineer
    N0 = 1 / (R * (Np-1)/Np * ebn0); % Es = R*(Np-1)/Np*Eb = 1 (pilot enerjisi dahil)
    s = sqrt(N0/2); % reel ve sanal kisim basina gurultu std

    err = zeros(nRx, 1); fe = zeros(nRx, 1); bits = 0;
    se = zeros(nRx, 1); P_sum = zeros(nRx, 1); h_pow = 0;
    while min(fe) < minFrameErr && bits < maxBits % her alici en az minFrameErr hatali cerceve gorsun
        u = randi([0 1], nBits, 1); % bilgi bitleri
        c = convenc([u; zeros(K-1, 1)], trellis);
        [x, is_pilot] = insert_pilots(1 - 2*c, Np, pilot); % BPSK: 0->+1, 1->-1, sonra pilot ekle
        h = generate_j0_channel(length(x), fd, Ns);
        y = h .* x + s*(randn(size(x)) + 1j*randn(size(x))); % kanal + AWGN

        h_hat = zeros(length(x), nRx); P = zeros(length(x), nRx);
        h_hat(:,1) = h; % known CSI: h_hat = h, P = 0
        [h_hat(:,2), P(:,2)] = estimate_ls(y, is_pilot, pilot); % sample-and-hold LS (P=0)
        [h_hat(:,3), P(:,3)] = estimate_kf(y, is_pilot, pilot, a, N0);
        [h_hat(:,4), P(:,4)] = estimate_kf(y, is_pilot, pilot, a_Np, N0);

        % pilotlari cikar, sadece veri sembolleri kalsin
        y = y(~is_pilot); h = h(~is_pilot);
        h_hat = h_hat(~is_pilot, :); P = P(~is_pilot, :);

        for r = 1:nRx
            soft = real(conj(h_hat(:,r)) .* y) ./ (N0 + P(:,r)); % Eq. (3)
            u_hat = vitdec(soft, trellis, tblen, 'term', 'unquant');
            e = sum(u ~= u_hat(1:nBits));
            err(r) = err(r) + e;
            fe(r) = fe(r) + (e > 0);
            se(r) = se(r) + sum(abs(h - h_hat(:,r)).^2);
            P_sum(r) = P_sum(r) + sum(P(:,r));
        end
        h_pow = h_pow + sum(abs(h).^2);
        bits = bits + nBits;
    end
    ber(:,i) = err / bits;
    nmse(:,i) = se / h_pow;
    P_avg(:,i) = P_sum / (bits/nBits * length(h));

    fprintf('Eb/N0 = %d dB, %d cerceve\n', EbN0_list(i), bits/nBits);
    for r = 1:nRx
        fprintf('  %-14s BER %.2e | NMSE %.4f | P %.4f | hatali cerceve %d\n', ...
            names{r}, ber(r,i), nmse(r,i), P_avg(r,i), fe(r));
    end
end

figure;
semilogy(EbN0_list, ber(1,:), 'o-', ...
    EbN0_list, ber(2,:), 's-', ...
    EbN0_list, ber(3,:), 'd-', ...
    EbN0_list, ber(4,:), '^-');
grid on;
xlabel('E_b/N_0 (dB)'); ylabel('BER');
title(sprintf('Coded BPSK, f_DT_s = %.3f, N_p = %d', fd, Np));
legend(names, 'Location', 'southwest');

% NOT: 100'den az hatali cerceve goren noktalar guvenilir degildir (maxBits siniri).
