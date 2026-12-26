clear; clc; close all;

% -------------------------------------------------------------------------
% Ana simulasyon: butun alicilar, Doppler hizlari, pilot araliklari ve Eb/N0
%
% Her (fd, Np, Eb/N0) noktasinda butun alicilar ayni cerceveleri kullanir ve
% hepsi pilot enerjisini oder. BER iki metrikle olculur:
%   ber    : Eq. (3), N0 + P
%   ber_P0 : standart metrik, P = 0
% Sonuclar her noktadan sonra sweep_results.mat dosyasina yazilir. Script
% yarida kesilirse tekrar calistirmak yeterli, biten noktalar atlanir.
% Bastan baslamak icin sweep_results.mat silinmeli. Grafikler: plot_sweep.m
%
% Sonuc dizileri: (alici, i_fd, i_Np, i_EbN0)
% -------------------------------------------------------------------------

parameters;
trellis = poly2trellis(K, gen); % durum gecis tablosu

S = load('kalmannet_nets.mat'); % egitilmis aglar
assert(isequal(S.fd_list, fd_list) && isequal(S.Np_list, Np_list), ...
    'parameters.m degismis: run_train_kalmannet ile aglari yeniden egitin');
assert(isfield(S.opt, 'a_rule') && strcmp(S.opt.a_rule, 'Np'), 'kalmannet_nets.mat eski surum');

names = {'Known CSI', 'LS', 'KF (1 sembol)', 'KF (Np)', 'KalmanNet (sup.)', 'KalmanNet (unsup.)'};
nRx = length(names);
nFd = length(fd_list); nNp = length(Np_list); nSNR = length(EbN0_list);

% sonuclarin hangi ayarlarla uretildigi; ayarlar degisirse eski dosya kullanilmaz
cfg.fd_list = fd_list; cfg.Np_list = Np_list; cfg.EbN0_list = EbN0_list;
cfg.nBits = nBits; cfg.minFrameErr = minFrameErr; cfg.maxBits = maxBits;
cfg.ls_mode = 'hold'; % invalidate old sweep_results.mat if LS changes
cfg.nets = S.nets;

results_file = 'sweep_results.mat';
if exist(results_file, 'file')
    old = load(results_file);
    assert(isequal(old.res.cfg, cfg), ...
        'sweep_results.mat baska ayarlarla uretilmis: silin veya adini degistirin');
    res = old.res;
else
    res.cfg = cfg;
    res.names = names;
    res.ber = nan(nRx, nFd, nNp, nSNR);
    res.ber_P0 = nan(nRx, nFd, nNp, nSNR);
    res.nmse = nan(nRx, nFd, nNp, nSNR);         % veri sembollerinde olculen NMSE
    res.P_avg = nan(nRx, nFd, nNp, nSNR);        % kestiricinin bildirdigi ortalama P
    res.frame_err = nan(nRx, nFd, nNp, nSNR);    % hatali cerceve sayisi (N0 + P)
    res.frame_err_P0 = nan(nRx, nFd, nNp, nSNR); % hatali cerceve sayisi (P = 0)
    res.frames = nan(nFd, nNp, nSNR);            % simule edilen cerceve sayisi
end

for i = 1:nFd
    for j = 1:nNp
        fd = fd_list(i);
        Np = Np_list(j);
        a = besselj(0, 2*pi*fd);              % 1 sembollik korelasyondan (proposal)
        a_Np = besselj(0, 2*pi*fd*Np)^(1/Np); % pilot araligindaki korelasyondan
        fprintf('\nfd = %.3f, Np = %d\n', fd, Np);

        for k = 1:nSNR
            if ~isnan(res.frames(i,j,k))
                continue; % bu nokta daha once bitmis
            end
            rng(10000*i + 100*j + k); % her noktanin kendi tohumu var, sira onemsiz

            ebn0 = 10^(EbN0_list(k)/10); % dB to lineer
            N0 = 1 / (R * (Np-1)/Np * ebn0); % Es = R*(Np-1)/Np*Eb = 1 (pilot enerjisi dahil)
            s = sqrt(N0/2); % reel ve sanal kisim basina gurultu std

            err = zeros(nRx, 1); err_P0 = zeros(nRx, 1);
            fe = zeros(nRx, 1); fe_P0 = zeros(nRx, 1);
            se = zeros(nRx, 1); P_sum = zeros(nRx, 1); h_pow = 0; bits = 0;
            while min(fe) < minFrameErr && bits < maxBits % her alici en az minFrameErr hatali cerceve gorsun
                u = randi([0 1], nBits, 1); % bilgi bitleri
                c = convenc([u; zeros(K-1, 1)], trellis);
                [x, is_pilot] = insert_pilots(1 - 2*c, Np, pilot); % BPSK: 0->+1, 1->-1, sonra pilot
                h = generate_j0_channel(length(x), fd, Ns);
                y = h .* x + s*(randn(size(x)) + 1j*randn(size(x))); % kanal + AWGN

                h_hat = zeros(length(x), nRx); P = zeros(length(x), nRx);
                h_hat(:,1) = h; % known CSI: h_hat = h, P = 0
                [h_hat(:,2), P(:,2)] = estimate_ls(y, is_pilot, pilot); % sample-and-hold LS (P=0)
                [h_hat(:,3), P(:,3)] = estimate_kf(y, is_pilot, pilot, a, N0);
                [h_hat(:,4), P(:,4)] = estimate_kf(y, is_pilot, pilot, a_Np, N0);
                [h_hat(:,5), P(:,5)] = estimate_kalmannet(y, is_pilot, pilot, a_Np, N0, fd, S.nets{i,j,1});
                [h_hat(:,6), P(:,6)] = estimate_kalmannet(y, is_pilot, pilot, a_Np, N0, fd, S.nets{i,j,2});

                % pilotlari cikar, sadece veri sembolleri kalsin
                y = y(~is_pilot); h = h(~is_pilot);
                h_hat = h_hat(~is_pilot, :); P = P(~is_pilot, :);

                for r = 1:nRx
                    m = real(conj(h_hat(:,r)) .* y);
                    u_hat = vitdec(m ./ (N0 + P(:,r)), trellis, tblen, 'term', 'unquant'); % Eq. (3)
                    e = sum(u ~= u_hat(1:nBits));
                    if r == 1 || r == 2
                        e_P0 = e; % P = 0 for Known CSI and LS, both metrics match
                    else
                        u_hat = vitdec(m / N0, trellis, tblen, 'term', 'unquant'); % P = 0
                        e_P0 = sum(u ~= u_hat(1:nBits));
                    end
                    err(r) = err(r) + e;            fe(r) = fe(r) + (e > 0);
                    err_P0(r) = err_P0(r) + e_P0;   fe_P0(r) = fe_P0(r) + (e_P0 > 0);
                    se(r) = se(r) + sum(abs(h - h_hat(:,r)).^2);
                    P_sum(r) = P_sum(r) + sum(P(:,r));
                end
                h_pow = h_pow + sum(abs(h).^2);
                bits = bits + nBits;
            end

            res.ber(:,i,j,k) = err / bits;
            res.ber_P0(:,i,j,k) = err_P0 / bits;
            res.nmse(:,i,j,k) = se / h_pow;
            res.P_avg(:,i,j,k) = P_sum / (bits/nBits * length(h));
            res.frame_err(:,i,j,k) = fe;
            res.frame_err_P0(:,i,j,k) = fe_P0;
            res.frames(i,j,k) = bits / nBits;
            save(results_file, 'res', '-v7');

            fprintf('  Eb/N0 = %2d dB, %5d cerceve | BER:', EbN0_list(k), res.frames(i,j,k));
            fprintf(' %.2e', res.ber(:,i,j,k));
            fprintf('\n');
        end
    end
end
fprintf('\nBitti. BER sirasi: %s\n', strjoin(names, ', '));
