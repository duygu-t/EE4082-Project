clear; clc; close all;

% -------------------------------------------------------------------------
% KalmanNet testi: Rayleigh kanal (J0) + pilot + kanal kestirimi
%
% test_rayleigh_estimators.m'ye iki KalmanNet ekler (supervised, unsupervised).
% Butun alicilar ayni cerceveyi (ayni bitler, kanal ve gurultu) kullanir.
% BER, Eq. (3) metrigi (N0+P) ve standart metrik (P = 0) ile ayri ayri olculur.
% Egitilmis aglar kalmannet_nets.mat dosyasindan okunur.
% -------------------------------------------------------------------------

parameters;

trellis = poly2trellis(K, gen); % durum gecis tablosu
i_fd = 2; i_Np = 2; % hangi Doppler hizi ve pilot araligi
fd = fd_list(i_fd);
Np = Np_list(i_Np);
S = load('kalmannet_nets.mat'); % egitilmis aglar
assert(isequal(S.fd_list, fd_list) && isequal(S.Np_list, Np_list), ...
    'parameters.m degismis: run_train_kalmannet ile aglari yeniden egitin');
assert(isfield(S.opt, 'a_rule') && strcmp(S.opt.a_rule, 'Np'), ...
    'kalmannet_nets.mat eski surum'); % verify nets were trained with a_Np
net_sup = S.nets{i_fd, i_Np, 1};
net_unsup = S.nets{i_fd, i_Np, 2};
a = besselj(0, 2*pi*fd); % AR(1) katsayisi, 1 sembollik korelasyondan (proposal)
a_Np = besselj(0, 2*pi*fd*Np)^(1/Np); % AR(1) katsayisi, pilot araligindaki korelasyondan

names = {'Known CSI', 'LS', 'KF (1 sembol)', 'KF (Np)', 'KalmanNet (sup.)', 'KalmanNet (unsup.)'};
nRx = length(names);
ber = zeros(nRx, length(EbN0_list));
ber_P0 = zeros(nRx, length(EbN0_list)); % ayni cerceveler, standart metrik (P = 0)
nmse = zeros(nRx, length(EbN0_list)); % veri sembollerinde olculen NMSE
P_avg = zeros(nRx, length(EbN0_list)); % kestiricinin bildirdigi ortalama P

for i = 1:length(EbN0_list)
    ebn0 = 10^(EbN0_list(i)/10); % dB to lineer
    N0 = 1 / (R * (Np-1)/Np * ebn0); % Es = R*(Np-1)/Np*Eb = 1 (pilot enerjisi dahil)
    s = sqrt(N0/2); % reel ve sanal kisim basina gurultu std

    err = zeros(nRx, 1); err_P0 = zeros(nRx, 1); fe = zeros(nRx, 1); bits = 0;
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
        [h_hat(:,5), P(:,5)] = estimate_kalmannet(y, is_pilot, pilot, a_Np, N0, fd, net_sup);   % use a_Np to match training
        [h_hat(:,6), P(:,6)] = estimate_kalmannet(y, is_pilot, pilot, a_Np, N0, fd, net_unsup); % use a_Np to match training

        % pilotlari cikar, sadece veri sembolleri kalsin
        y = y(~is_pilot); h = h(~is_pilot);
        h_hat = h_hat(~is_pilot, :); P = P(~is_pilot, :);

        for r = 1:nRx
            soft = real(conj(h_hat(:,r)) .* y) ./ (N0 + P(:,r)); % Eq. (3)
            u_hat = vitdec(soft, trellis, tblen, 'term', 'unquant');
            e = sum(u ~= u_hat(1:nBits));
            err(r) = err(r) + e;
            soft = real(conj(h_hat(:,r)) .* y) / N0; % P = 0
            u_hat = vitdec(soft, trellis, tblen, 'term', 'unquant');
            err_P0(r) = err_P0(r) + sum(u ~= u_hat(1:nBits));
            fe(r) = fe(r) + (e > 0);
            se(r) = se(r) + sum(abs(h - h_hat(:,r)).^2);
            P_sum(r) = P_sum(r) + sum(P(:,r));
        end
        h_pow = h_pow + sum(abs(h).^2);
        bits = bits + nBits;
    end
    ber(:,i) = err / bits;
    ber_P0(:,i) = err_P0 / bits;
    nmse(:,i) = se / h_pow;
    P_avg(:,i) = P_sum / (bits/nBits * length(h));

    fprintf('Eb/N0 = %d dB, %d cerceve\n', EbN0_list(i), bits/nBits);
    for r = 1:nRx
        fprintf('  %-18s BER %.2e | BER (P=0) %.2e | NMSE %.4f | P %.4f | hatali cerceve %d\n', ...
            names{r}, ber(r,i), ber_P0(r,i), nmse(r,i), P_avg(r,i), fe(r));
    end
end

markers = {'o-', 's-', 'd-', '^-', 'v-', 'x-'};
renk = [37 125 224; 244 114 48; 0 184 148; 242 166 0; 238 127 172; 0 138 23] / 255;
figure;
for r = 1:nRx
    semilogy(EbN0_list, ber(r,:), markers{r}, 'Color', renk(r,:), 'LineWidth', 1.5); hold on;
end
grid on;
xlabel('E_b/N_0 (dB)'); ylabel('BER');
title(sprintf('Coded BPSK, f_DT_s = %.3f, N_p = %d', fd, Np));
legend(names, 'Location', 'southwest');

figure;
for r = 2:nRx % known CSI'da hata yok
    semilogy(EbN0_list, nmse(r,:), markers{r}, 'Color', renk(r,:), 'LineWidth', 1.5); hold on;
end
grid on;
xlabel('E_b/N_0 (dB)'); ylabel('NMSE');
title(sprintf('Channel Estimation, f_DT_s = %.3f, N_p = %d', fd, Np));
legend(names(2:end), 'Location', 'southwest');

% NOT: 100'den az hatali cerceve goren noktalar guvenilir degildir (maxBits siniri).
