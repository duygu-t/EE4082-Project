clear; clc; close all;

% Rayleigh kanal (J0) + Known CSI doğrulama testi

parameters;

trellis = poly2trellis(K, gen); % durum gecis tablosu
fd = fd_list(1); % ilk Doppler hizi 

ber_uncoded = zeros(size(EbN0_list));
ber_coded = zeros(size(EbN0_list));

for i = 1:length(EbN0_list)
    ebn0 = 10^(EbN0_list(i)/10); % dB to lineer
    s_uncoded = sqrt(1 / (2*ebn0)); % kodsuz gurultu std
    s_coded = sqrt(1 / (2*R*ebn0)); % kodlu gurultu std (Es = R*Eb)
    N0 = 2*s_coded^2; % kodlu durumda karmasik gurultu varyansi, w ~ CN(0, N0)

    % uncoded BPSK
    err = 0;
    fe = 0;
    bits = 0;
    while fe < minFrameErr && bits < maxBits
        u = randi([0 1], nBits, 1); % bilgi bitleri
        x = 1 - 2*u; % BPSK: 0->+1, 1->-1
        h = generate_j0_channel(nBits, fd, Ns); % Rayleigh kanal katsayilari
        y = h .* x + s_uncoded*(randn(size(x)) + 1j*randn(size(x))); % kanal + AWGN

        u_hat = real(conj(h) .* y) < 0; % known CSI esitleme ve sert karar
        e = sum(u ~= u_hat);
        err = err + e;
        fe = fe + (e > 0);
        bits = bits + nBits;
    end
    ber_uncoded(i) = err / bits;

    % coded BPSK + soft Viterbi
    err = 0; fe = 0; bits = 0;
    while fe < minFrameErr && bits < maxBits
        u = randi([0 1], nBits, 1);
        c = convenc([u; zeros(K-1, 1)], trellis);
        x = 1 - 2*c;
        h = generate_j0_channel(length(x), fd, Ns);
        y = h .* x + s_coded*(randn(size(x)) + 1j*randn(size(x)));

        soft = real(conj(h) .* y) / N0; % Eq. (3), known CSI: h_hat = h, P = 0
        u_hat = vitdec(soft, trellis, tblen, 'term', 'unquant');
        e = sum(u ~= u_hat(1:nBits));
        err = err + e;
        fe = fe + (e > 0); % bu frame en az 1 hata varsa sayaci 1 artir
        bits = bits + nBits;
    end
    ber_coded(i) = err / bits;

    fprintf('Eb/N0 = %d dB | uncoded: %.2e | coded: %.2e\n', ...
        EbN0_list(i), ber_uncoded(i), ber_coded(i));
end

figure;
semilogy(EbN0_list, ber_uncoded, 'o-', ...
    EbN0_list, berfading(EbN0_list, 'psk', 2, 1), '--', ... % teorik Rayleigh BPSK
    EbN0_list, ber_coded, 's-');
grid on;
xlabel('E_b/N_0 (dB)'); ylabel('BER');
legend('Uncoded', 'Theory (berfading)', 'Coded (Known CSI)');