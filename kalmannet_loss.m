function [L, G] = kalmannet_loss(net, Y, H, a, Np, w, mode)
% KalmanNet egitim kaybi L ve agirliklara gore gradyani G
% Deep Learning Toolbox gerekmez: gradyan zincir kuraliyla elle hesaplanir
% (backpropagation through time). Dogrulamasi: test_kalmannet_gradient.m
%
% Y    : pilotlardaki gozlem, y/pilot (T x B: T pilot, B cerceve)
% H    : gercek kanal (Np x T x B), sadece supervised modda kullanilir
% w    : cerceve agirliklari (1 x B)
% mode : 'supervised'   -> butun sembollerde |h - h_hat|^2
%        'unsupervised' -> pilotlarda |y/pilot - h_pred|^2, gercek kanal kullanilmaz

[T, B] = size(Y);
nH = length(net.bu);
A = a^Np; % bir pilottan sonraki pilota ongoru katsayisi

% --- ileri yon ---
s = zeros(nH, B); dh = zeros(1, B); h_pred = zeros(1, B);
h_hat = zeros(T, B); innov = zeros(T, B); K = zeros(T, B);
mem = cell(T, 1);
for k = 1:T
    innov(k,:) = Y(k,:) - h_pred;
    [K(k,:), s, mem{k}] = kalmannet_step(net, innov(k,:), dh, s);
    dh = K(k,:) .* innov(k,:);
    h_hat(k,:) = h_pred + dh;   % duzeltme, Eq. (2)
    h_pred = A * h_hat(k,:);    % sonraki pilot icin ongoru
end

% --- kayip ve h_hat'e gore gradyani ---
% karmasik gradyan tanimi: g = dL/dRe + 1j*dL/dIm
gL = zeros(T, B);
L = 0;
if strcmp(mode, 'supervised')
    n = T * B * Np;
    for i = 0:Np-1 % pilottan sonraki i. sembolde kestirim a^i * h_hat
        D = a^i * h_hat - reshape(H(i+1,:,:), T, B);
        L = L + sum(sum(w .* abs(D).^2)) / n;
        gL = gL + 2 * a^i * (w .* D) / n;
    end
else
    n = (T-1) * B;
    D = innov(2:T,:); % ilk innovation'da ongoru yok, kayba katilmaz
    L = sum(sum(w .* abs(D).^2)) / n;
    gL(1:T-1,:) = -2 * A * (w .* D) / n;
end

% --- geri yon ---
names = fieldnames(net);
for i = 1:length(names)
    G.(names{i}) = zeros(size(net.(names{i})));
end
gs = zeros(nH, B); gh = zeros(1, B); gdh = zeros(1, B); % sonraki adimdan gelen gradyanlar
for k = T:-1:1
    m = mem{k};
    gcorr = gL(k,:) + gh + gdh;             % dh = K*innov'a gore
    gpred = gL(k,:) + gh;                   % h_pred'e gore (h_hat uzerinden)
    gK = real(gcorr .* conj(innov(k,:)));
    gin = gcorr .* K(k,:);                  % innov'a gore

    go = gK .* K(k,:) .* (1 - K(k,:));      % sigmoid
    G.V = G.V + go * m.s.';
    G.c = G.c + sum(go);
    gsn = gs + net.V.' * go;                % yeni gizli duruma gore

    du = gsn .* (m.g - m.s_prev) .* m.u .* (1 - m.u);
    dg = gsn .* m.u .* (1 - m.g.^2);
    gr = net.Ug.' * dg;
    dr = gr .* m.s_prev .* m.r .* (1 - m.r);

    G.Wu = G.Wu + du*m.z.'; G.Uu = G.Uu + du*m.s_prev.';         G.bu = G.bu + sum(du, 2);
    G.Wr = G.Wr + dr*m.z.'; G.Ur = G.Ur + dr*m.s_prev.';         G.br = G.br + sum(dr, 2);
    G.Wg = G.Wg + dg*m.z.'; G.Ug = G.Ug + dg*(m.r.*m.s_prev).';  G.bg = G.bg + sum(dg, 2);

    gs = gsn .* (1 - m.u) + gr .* m.r + net.Uu.'*du + net.Ur.'*dr;
    gz = net.Wu.'*du + net.Wr.'*dr + net.Wg.'*dg;
    gin = gin + gz(1,:) + 1j*gz(2,:);
    gdh = gz(3,:) + 1j*gz(4,:);
    gh = A * (gpred - gin);                 % innov = Y - h_pred
end
end
