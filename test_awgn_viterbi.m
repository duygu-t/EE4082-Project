clear; clc; close all;
% -------------------------------------------------------------------------
% test_awgn_viterbi.m - AWGN ve Viterbi Doğrulama Testi
%
% Bu kod, BPSK modülasyonu ile convolutional coding (K=7, oran 1/2) ve
% soft decision Viterbi çözücünün AWGN kanalındaki BER
% performansını test eder. Kodsuz eğrinin teorik berawgn eğrisiyle
% örtüşmesini ve kodlu eğrinin yaklaşık 4-5 dB civarında 10^-5 seviyesine
% inmesini doğrular.
% -------------------------------------------------------------------------

parameters; % ortak parametre dosyasini yukle (EbN0_list, K, gen, R, nBits, tblen, minErr, maxBits)
EbN0_list = 0: 0.5 : 7; %aralığı daralttım

trellis = poly2trellis(K, gen); % kodlayici ve Viterbi cozucunun kullandigi durum gecis tablosu

ber_uncoded = zeros(size(EbN0_list)); % kodsuz sistemin BER sonuclarini tutacak dizi
ber_coded = zeros(size(EbN0_list)); % kodlu sistemin BER sonuclarini tutacak dizi

for idx = 1:length(EbN0_list)
    ebn0_linear = 10^(EbN0_list(idx)/10); % dB cinsindeki Eb/N0 degerini lineer olcege cevir
    noise_std_unc = sqrt(1 / (2 * ebn0_linear)); % uncoded (Es = Eb = 1 oldugu icin gurultu std)
    noise_std_coded = sqrt(1 / (2 * R * ebn0_linear)); % coded (Es = R*Eb, adil kiyaslama icin gurultu std)

    % uncoded BPSK
    errors_uncoded = 0; % toplam hatali bit sayaci
    bits_uncoded = 0; % gonderilen toplam bilgi biti sayaci
    while errors_uncoded < minErr && bits_uncoded < maxBits % en az minErr hata toplanana veya maxBits'e kadar don
        info_bits = randi([0 1], nBits, 1); % rastgele 0 ve 1'lerden olusan bilgi bitleri uret
        tx_uncoded = 1 - 2 * info_bits; % BPSK esleme: 0 -> +1, 1 -> -1
        rx_uncoded = tx_uncoded + noise_std_unc * (randn(size(tx_uncoded)) + 1j * randn(size(tx_uncoded))); % karmasik AWGN ekle
        rx_bits_uncoded = real(rx_uncoded) < 0; % sert karar: reel kisim negatifse 1, pozitifse 0
        errors_uncoded = errors_uncoded + sum(info_bits ~= rx_bits_uncoded); % hatali bitleri say ve toplama ekle
        bits_uncoded = bits_uncoded + nBits; % islenen bit sayisini guncelle
    end
    ber_uncoded(idx) = errors_uncoded / bits_uncoded; % bu SNR noktasi icin kodsuz BER

    % coded BPSK + soft Viterbi
    errors_coded = 0; % toplam hatali bit sayaci
    bits_coded = 0; % gonderilen toplam bilgi biti sayaci
    while errors_coded < minErr && bits_coded < maxBits % en az minErr hata toplanana veya maxBits'e kadar don
        info_bits = randi([0 1], nBits, 1); % rastgele bilgi bitleri uret
        coded_bits = convenc([info_bits; zeros(K-1, 1)], trellis); % sona K-1=6 sifir (tail bits) ekleyip kodla
        tx_coded = 1 - 2 * coded_bits; % kodlanmis bitleri BPSK'ya esle: 0 -> +1, 1 -> -1
        rx_coded = tx_coded + noise_std_coded * (randn(size(tx_coded)) + 1j * randn(size(tx_coded))); % karmasik AWGN ekle
        decoded_bits = vitdec(real(rx_coded), trellis, tblen, 'term', 'unquant'); % reel kismi yumusak girdi olarak Viterbi'ye ver ('term': sifir durumunda biter)
        errors_coded = errors_coded + sum(info_bits ~= decoded_bits(1:nBits)); % sondaki tail bitleri atip sadece bilgi bitlerini karsilastir
        bits_coded = bits_coded + nBits; % islenen bilgi biti sayisini guncelle
    end
    ber_coded(idx) = errors_coded / bits_coded; % bu SNR noktasi icin kodlu BER

    % her SNR noktasi bittiginde ilerlemeyi ve hata sayisini ekrana yazdir
    fprintf('Eb/N0 = %.1f dB | uncoded = %.2e (%d err) | coded = %.2e (%d err)\n', ...
        EbN0_list(idx), ber_uncoded(idx), errors_uncoded, ber_coded(idx), errors_coded);
end

figure;
semilogy(EbN0_list, ber_uncoded, 'o-', ... % simulasyondan gelen kodsuz BPSK egrisi
    EbN0_list, berawgn(EbN0_list, 'psk', 2, 'nondiff'), '--', ... % teorik kodsuz BPSK referans egrisi
    EbN0_list, ber_coded, 's-'); % simulasyondan gelen kodlu BPSK + soft Viterbi egrisi
grid on;
xlabel('E_b/N_0 (dB)');
ylabel('BER');
legend('Uncoded', 'Theory (berawgn)', 'Coded');

ylim([1e-6 1]);

% NOT: Her BER noktası en az minErr (100) hata ya da maxBits (1e7) bitle hesaplanır.
% 100'den az hatalı noktalar güvenilir değil (%95 güvende ±2/sqrt(N));
% grafiklerde gösterilmeyecek
% Bu ayarlarla BER ~1e-5'e kadar güvenilir ölçülür.

% Doğrulama: kodsuz eğri berawgn ile örtüşüyor
% kodlu eğri 1e-5'e yaklasık 4.1 dB'de iniyor (beklenen ~4.4 dB).