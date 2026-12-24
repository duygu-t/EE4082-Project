clear; clc; close all;

% main_sweep.m sonuclarini cizer (sweep_results.mat).
% Satirlar Doppler hizi, sutunlar pilot araligi. minFrameErr'den az hatali
% cerceve goren BER noktalari guvenilir olmadigi icin cizilmez.

S = load('sweep_results.mat');
res = S.res; cfg = res.cfg; names = res.names;
nRx = length(names); nFd = length(cfg.fd_list); nNp = length(cfg.Np_list);

markers = {'o-', 's-', 'd-', '^-', 'v-', 'x-'};
renk = [37 125 224; 244 114 48; 0 184 148; 242 166 0; 238 127 172; 0 138 23] / 255;

ber = res.ber;
ber(res.frame_err < cfg.minFrameErr) = NaN;
veri = {ber, res.nmse};
eksen = {'BER', 'NMSE'};
ilk = [1 2]; % NMSE'de known CSI yok (hata 0)

for q = 1:2
    figure('Name', eksen{q}, 'Position', [50 50 1200 900]);
    for i = 1:nFd
        for j = 1:nNp
            subplot(nFd, nNp, (i-1)*nNp + j);
            for r = ilk(q):nRx
                semilogy(cfg.EbN0_list, squeeze(veri{q}(r,i,j,:)), markers{r}, ...
                    'Color', renk(r,:), 'LineWidth', 1.2, 'MarkerSize', 5);
                hold on;
            end
            grid on;
            xlim([min(cfg.EbN0_list) max(cfg.EbN0_list)]);
            title(sprintf('f_DT_s = %.3f, N_p = %d', cfg.fd_list(i), cfg.Np_list(j)));
            if i == nFd, xlabel('E_b/N_0 (dB)'); end
            if j == 1, ylabel(eksen{q}); end
            if i == 1 && j == 1
                legend(names(ilk(q):end), 'Location', 'southwest', 'FontSize', 7);
            end
        end
    end
end
