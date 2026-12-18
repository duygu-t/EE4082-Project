clear; clc; close all;

% -------------------------------------------------------------------------
% Bu kod, generate_j0_channel.m fonksiyonunun doğru çalışıp çalışmadığını
% kontrol eder. Listedeki her Doppler hızı (fd) için çok sayıda rastgele
% kanal üretip ortalamasını alır kanalın ortalama gücünün 1'e yakın
% olduğunu ve otokorelasyonunun teorik J0 eğrisiyle uyumlu olduğunu sayısal
% olarak yazdırır ve grafikte karşılaştırır.
% -------------------------------------------------------------------------

parameters;

num_symbols_per_frame = 1000;   % Number of symbols per frame (N)
num_frames = 500;   % Number of channel frames to average over
max_delay_samples = 100;  % Maximum delay (lag) for autocorrelation
delay_list = 0:max_delay_samples;   % Delay steps from 0 to 100 (l)

figure; hold on; grid on;
colors = ['r', 'g', 'b'];

for i = 1:length(fd_list)
    fd = fd_list(i);
    avg_power = 0;
    avg_acf = zeros(size(delay_list)); %autocorrelation toplamlarını biriktireceğimiz vektör oluşturma

    for f = 1:num_frames %iç döngü monte carlo ortalaması
        h = generate_j0_channel(num_symbols_per_frame, fd, Ns);
        avg_power = avg_power + mean(abs(h).^2); % son terim karmaşık kanal katsayısının anlık gücü |h[n]|^2 

        % Unbiased autocorrelation for lags -max_delay_samples..+max_delay_samples
        % otokorelasyon kanalın hafızasını ve zaman içinde ne kadar hızlı değiştiğini tek bir eğride özetler
        r = xcorr(h, max_delay_samples, 'unbiased');
       
        avg_acf = avg_acf + r(max_delay_samples+1:end).';
    end

    avg_power = avg_power / num_frames;
    avg_acf   = avg_acf / num_frames;
    j0_theory = besselj(0, 2*pi*fd*delay_list);
    max_error = max(abs(real(avg_acf) - j0_theory));

    fprintf('fd = %.3f | Avg Power = %.3f | Max Error = %.4f\n', fd, avg_power, max_error);

    plot(delay_list, real(avg_acf), [colors(i) '-'],  'LineWidth', 1.5, 'DisplayName', sprintf('Sim fd=%.3f', fd));
    plot(delay_list, j0_theory,     [colors(i) '--'], 'LineWidth', 1.2, 'DisplayName', sprintf('J0  fd=%.3f', fd));
end

xlabel('Delay (symbols)');
ylabel('Autocorrelation');
title(sprintf('J0 Channel Validation (N_s = %d, %d frames)', Ns, num_frames));
legend('Location', 'northeast');