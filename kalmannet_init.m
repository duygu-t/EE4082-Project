function net = kalmannet_init(nH)
% KalmanNet kazanc agi icin rastgele baslangic agirliklari
% Yapi: 4 girdi -> nH birimli GRU -> dogrusal katman + sigmoid -> kazanc K (0 ile 1 arasi)
% GRU'nun uc parcasi var: u (update kapisi), r (reset kapisi), g (aday durum)

nIn = 4;
parts = {'u', 'r', 'g'};
for i = 1:3
    net.(['W' parts{i}]) = randn(nH, nIn) / sqrt(nIn);      % girdi agirliklari
    net.(['U' parts{i}]) = 0.5 * randn(nH, nH) / sqrt(nH);  % onceki durumun agirliklari
    net.(['b' parts{i}]) = zeros(nH, 1);
end
net.V = 0.1 * randn(1, nH) / sqrt(nH);  % cikis katmani
net.c = 0;                              % baslangicta K yaklasik 0.5
end
