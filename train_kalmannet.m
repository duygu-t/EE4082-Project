function [net, history] = train_kalmannet(fd, Np, mode, opt)
% Tek bir (fd, Np) cifti icin KalmanNet egitimi (Adam)
% mode : 'supervised' veya 'unsupervised'
% opt  : kalmannet_options.m icinde tanimli egitim ayarlari
%
% Her adimda yeni rastgele cerceveler uretilir. Cercevelerin Eb/N0 degeri
% opt.EbN0_range icinde rastgele secilir; aga N0 verilmez.

rng(opt.seed);
% Use pilot-spacing correlation when a_rule is 'Np' (matches main_sweep and saved nets)
if isfield(opt, 'a_rule') && strcmp(opt.a_rule, 'Np')
    a = besselj(0, 2*pi*fd*Np)^(1/Np); % pilot-spacing correlation
else
    a = besselj(0, 2*pi*fd);           % 1-symbol correlation
end
net = kalmannet_init(opt.nH);
names = fieldnames(net);
for i = 1:length(names)
    m1.(names{i}) = zeros(size(net.(names{i}))); % Adam: gradyan ortalamasi
    m2.(names{i}) = zeros(size(net.(names{i}))); % Adam: kare gradyan ortalamasi
end
history = zeros(opt.nIter, 1);
T = opt.nSym / Np; % cerceve basina pilot sayisi

for t = 1:opt.nIter
    % egitim cerceveleri
    N = T * Np;
    H = zeros(N, opt.B);
    for b = 1:opt.B
        H(:,b) = generate_j0_channel(N, fd, opt.Ns);
    end
    H = reshape(H, Np, T, opt.B); % H(1,:,:) pilot konumlaridir
    EbN0 = opt.EbN0_range(1) + diff(opt.EbN0_range) * rand(1, opt.B);
    N0 = 1 ./ (opt.R * (Np-1)/Np * 10.^(EbN0/10)) / abs(opt.pilot)^2;
    Y = reshape(H(1,:,:), T, opt.B) + ...
        sqrt(N0/2) .* (randn(T, opt.B) + 1j*randn(T, opt.B));

    % dusuk SNR'li cerceveler kaybi domine etmesin diye agirliklandirma
    w = 1 ./ (N0 + 1 - besselj(0, 2*pi*fd*Np)^2);
    w = w / mean(w);

    [history(t), G] = kalmannet_loss(net, Y, H, a, Np, w, mode);

    % gradyan kirpma + Adam, ogrenme hizi kosinus ile azalir
    g2 = 0;
    for i = 1:length(names)
        g2 = g2 + sum(G.(names{i})(:).^2);
    end
    scale = min(1, 1/sqrt(g2));
    lr = opt.lr * (0.01 + 0.99 * (1 + cos(pi*t/opt.nIter))/2);
    for i = 1:length(names)
        q = names{i};
        g = G.(q) * scale;
        m1.(q) = 0.9*m1.(q) + 0.1*g;
        m2.(q) = 0.999*m2.(q) + 0.001*g.^2;
        net.(q) = net.(q) - lr * (m1.(q)/(1-0.9^t)) ./ (sqrt(m2.(q)/(1-0.999^t)) + 1e-8);
    end
end
end
