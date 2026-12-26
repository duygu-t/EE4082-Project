clear; clc; close all;

% -------------------------------------------------------------------------
% Generate all report and IEEE SIU 2027 figures from sweep_results.mat
% and kalmannet_nets.mat, saving 300-DPI white-background PNGs under results/.
%
% Figures produced:
%   1. results/fig1_ber_vs_ebn0.png             (3x3 grid: BER vs Eb/N0)
%   2. results/fig2_nmse_vs_ebn0.png            (3x3 grid: NMSE vs Eb/N0)
%   3. results/fig3_ber_vs_np.png               (2x3 grid: BER vs Np at 10 & 16 dB)
%   4. results/fig4_ablation_pn.png             (3x3 grid: Pn>0 vs Pn=0 ablation, 8-20 dB)
%   5. results/fig5_uncertainty_calibration.png (3x3 grid: Reported P_avg vs true NMSE)
%   6. results/fig6_training_loss.png           (3x3 grid: KalmanNet training convergence)
% -------------------------------------------------------------------------

S = load('sweep_results.mat');
res = S.res; cfg = res.cfg;
nRx = length(res.names);
nFd = length(cfg.fd_list);
nNp = length(cfg.Np_list);

labels = {'Known CSI', 'LS (hold)', 'KF (1-sym)', 'KF (N_p)', 'KalmanNet (sup.)', 'KalmanNet (unsup.)'};
markers = {'o-', 's-', 'd-', '^-', 'v-', 'x-'};
colors = [0 102 204; 230 97 1; 0 158 115; 213 155 0; 204 51 119; 27 120 55] / 255;

outDir = 'results';
if ~exist(outDir, 'dir'), mkdir(outDir); end

% Mask statistically unreliable BER points (< minFrameErr frame errors)
ber = res.ber;
ber(res.frame_err < cfg.minFrameErr) = NaN;
ber_P0 = res.ber_P0;
ber_P0(res.frame_err_P0 < cfg.minFrameErr) = NaN;

% Helper to enforce clean white IEEE light theme (overrides MATLAB R2025b dark mode)
makeFig = @(name, pos) setLightTheme(figure('Name', name, 'Visible', 'off', 'Position', pos));

% ---- Fig 1 & Fig 2: BER vs Eb/N0 and NMSE vs Eb/N0 (3x3 grid) ----
datasets = {ber, res.nmse};
ylabels = {'BER', 'NMSE'};
firstRx = [1 2];
fnames = {'fig1_ber_vs_ebn0.png', 'fig2_nmse_vs_ebn0.png'};
titles = {'Coded BPSK BER vs. E_b/N_0', 'Channel Estimation NMSE vs. E_b/N_0'};

for q = 1:2
    fig = makeFig(ylabels{q}, [50 50 1250 900]);
    for i = 1:nFd
        for j = 1:nNp
            subplot(nFd, nNp, (i-1)*nNp + j);
            for r = firstRx(q):nRx
                semilogy(cfg.EbN0_list, squeeze(datasets{q}(r,i,j,:)), markers{r}, ...
                    'Color', colors(r,:), 'LineWidth', 1.35, 'MarkerSize', 5);
                hold on;
            end
            grid on;
            xlim([min(cfg.EbN0_list) max(cfg.EbN0_list)]);
            title(sprintf('f_DT_s = %.3f, N_p = %d', cfg.fd_list(i), cfg.Np_list(j)));
            if i == nFd, xlabel('E_b/N_0 (dB)'); end
            if j == 1, ylabel(ylabels{q}); end
            if i == 1 && j == 1
                legend(labels(firstRx(q):end), 'Location', 'southwest', 'FontSize', 7.5);
            end
        end
    end
    sgtitle(titles{q}, 'FontWeight', 'bold', 'Color', 'k');
    exportgraphics(fig, fullfile(outDir, fnames{q}), 'Resolution', 300, 'BackgroundColor', 'white');
    close(fig);
end

% ---- Fig 3: BER vs Pilot Spacing Np (2x3 grid: 10 dB and 16 dB) ----
snr_targets = [10 16];
fig3 = makeFig('BER vs Np', [50 50 1200 680]);
for sIdx = 1:length(snr_targets)
    k = find(cfg.EbN0_list == snr_targets(sIdx), 1);
    for i = 1:nFd
        subplot(length(snr_targets), nFd, (sIdx-1)*nFd + i);
        for r = 1:nRx
            semilogy(cfg.Np_list, squeeze(ber(r,i,:,k)), markers{r}, ...
                'Color', colors(r,:), 'LineWidth', 1.45, 'MarkerSize', 6);
            hold on;
        end
        grid on;
        xticks(cfg.Np_list);
        xlim([min(cfg.Np_list)-1 max(cfg.Np_list)+1]);
        title(sprintf('f_DT_s = %.3f, E_b/N_0 = %d dB', cfg.fd_list(i), snr_targets(sIdx)));
        if sIdx == length(snr_targets), xlabel('Pilot Spacing N_p'); end
        if i == 1, ylabel('BER'); end
        if sIdx == 1 && i == 1
            legend(labels, 'Location', 'northwest', 'FontSize', 7.5);
        end
    end
end
sgtitle('Coded BPSK BER vs. Pilot Spacing (N_p)', 'FontWeight', 'bold', 'Color', 'k');
exportgraphics(fig3, fullfile(outDir, 'fig3_ber_vs_np.png'), 'Resolution', 300, 'BackgroundColor', 'white');
close(fig3);

% ---- Fig 4: Uncertainty Metric Ablation (N0 + Pn vs Pn = 0, zoomed 8-20 dB) ----
ablRx = [4 5 6];
kMask = cfg.EbN0_list >= 8;
snrSub = cfg.EbN0_list(kMask);
fig4 = makeFig('Pn Ablation', [50 50 1250 900]);
for i = 1:nFd
    for j = 1:nNp
        subplot(nFd, nNp, (i-1)*nNp + j);
        legEntries = {};
        for idx = 1:length(ablRx)
            r = ablRx(idx);
            semilogy(snrSub, squeeze(ber(r,i,j,kMask)), markers{r}, ...
                'Color', colors(r,:), 'LineWidth', 1.4, 'MarkerSize', 5);
            hold on;
            semilogy(snrSub, squeeze(ber_P0(r,i,j,kMask)), [markers{r}(1) '--'], ...
                'Color', colors(r,:), 'LineWidth', 1.15, 'MarkerSize', 4);
            legEntries{end+1} = [labels{r} ' (N_0+P_n)']; %#ok<SAGROW>
            legEntries{end+1} = [labels{r} ' (P_n=0)']; %#ok<SAGROW>
        end
        grid on;
        xlim([8 20]);
        title(sprintf('f_DT_s = %.3f, N_p = %d', cfg.fd_list(i), cfg.Np_list(j)));
        if i == nFd, xlabel('E_b/N_0 (dB)'); end
        if j == 1, ylabel('BER'); end
        if i == 1 && j == 1
            legend(legEntries, 'Location', 'southwest', 'FontSize', 6.5);
        end
    end
end
sgtitle('Ablation: Uncertainty-Aware Metric (N_0 + P_n, solid) vs. Standard Metric (P_n = 0, dashed)', ...
    'FontWeight', 'bold', 'Color', 'k');
exportgraphics(fig4, fullfile(outDir, 'fig4_ablation_pn.png'), 'Resolution', 300, 'BackgroundColor', 'white');
close(fig4);

% ---- Fig 5: Uncertainty Calibration (True NMSE vs Reported P_avg) ----
calRx = [3 4 5 6];
fig5 = makeFig('Calibration', [50 50 1250 900]);
for i = 1:nFd
    for j = 1:nNp
        subplot(nFd, nNp, (i-1)*nNp + j);
        legEntries = {};
        for idx = 1:length(calRx)
            r = calRx(idx);
            semilogy(cfg.EbN0_list, squeeze(res.nmse(r,i,j,:)), markers{r}, ...
                'Color', colors(r,:), 'LineWidth', 1.35, 'MarkerSize', 4.5);
            hold on;
            semilogy(cfg.EbN0_list, squeeze(res.P_avg(r,i,j,:)), '--', ...
                'Color', colors(r,:), 'LineWidth', 1.25);
            legEntries{end+1} = [labels{r} ' NMSE']; %#ok<SAGROW>
            legEntries{end+1} = [labels{r} ' P_{avg}']; %#ok<SAGROW>
        end
        grid on;
        xlim([min(cfg.EbN0_list) max(cfg.EbN0_list)]);
        title(sprintf('f_DT_s = %.3f, N_p = %d', cfg.fd_list(i), cfg.Np_list(j)));
        if i == nFd, xlabel('E_b/N_0 (dB)'); end
        if j == 1, ylabel('MSE / Variance'); end
        if i == 1 && j == 1
            legend(legEntries, 'Location', 'southwest', 'FontSize', 6.2);
        end
    end
end
sgtitle('Uncertainty Calibration: Measured NMSE (solid) vs. Reported P_{avg} (dashed)', ...
    'FontWeight', 'bold', 'Color', 'k');
exportgraphics(fig5, fullfile(outDir, 'fig5_uncertainty_calibration.png'), 'Resolution', 300, 'BackgroundColor', 'white');
close(fig5);

% ---- Fig 6: KalmanNet Training Loss Convergence (dual y-axis) ----
if exist('kalmannet_nets.mat', 'file')
    N = load('kalmannet_nets.mat');
    fig6 = makeFig('Training Loss', [50 50 1250 900]);
    win = 25;
    for i = 1:nFd
        for j = 1:nNp
            ax = subplot(nFd, nNp, (i-1)*nNp + j);
            hs = N.history{i,j,1};
            hu = N.history{i,j,2};
            it = 1:length(hs);
            yyaxis(ax, 'left');
            plot(it, movmean(hs, win), '-', 'Color', colors(5,:), 'LineWidth', 1.5);
            ax.YColor = colors(5,:);
            if j == 1, ylabel('Supervised Loss'); end

            yyaxis(ax, 'right');
            plot(it, movmean(hu, win), '-', 'Color', colors(6,:), 'LineWidth', 1.5);
            ax.YColor = colors(6,:);
            if j == nNp, ylabel('Unsupervised Loss'); end

            grid on;
            xlim([1 length(hs)]);
            title(sprintf('f_DT_s = %.3f, N_p = %d', cfg.fd_list(i), cfg.Np_list(j)));
            if i == nFd, xlabel('Training Iteration'); end
            if i == 1 && j == 1
                legend({'Supervised (left)', 'Unsupervised (right)'}, 'Location', 'northeast', 'FontSize', 7.5);
            end
        end
    end
    sgtitle('KalmanNet Training Convergence (25-step Moving Average)', 'FontWeight', 'bold', 'Color', 'k');
    exportgraphics(fig6, fullfile(outDir, 'fig6_training_loss.png'), 'Resolution', 300, 'BackgroundColor', 'white');
    close(fig6);
end

% ---- Console summary of ablation gains ----
fprintf('\n=== Pn>0 vs Pn=0 Max Relative BER Reduction (reliable points) ===\n');
for i = 1:nFd
    for j = 1:nNp
        fprintf('fd=%.3f Np=%2d | ', cfg.fd_list(i), cfg.Np_list(j));
        for idx = 1:length(ablRx)
            r = ablRx(idx);
            b1 = squeeze(ber(r,i,j,:));
            b0 = squeeze(ber_P0(r,i,j,:));
            rel = (b0 - b1) ./ b0 * 100;
            [bestGain, bestK] = max(rel);
            if isnan(bestGain)
                fprintf('%s: N/A | ', labels{r});
            else
                fprintf('%s: %+.1f%% (@%ddB) | ', labels{r}, bestGain, cfg.EbN0_list(bestK));
            end
        end
        fprintf('\n');
    end
end
fprintf('All figures saved under %s/.\n', outDir);

function fig = setLightTheme(fig)
    if exist('theme', 'file') || exist('theme', 'builtin')
        theme(fig, 'light');
    end
    fig.Color = 'w';
end
