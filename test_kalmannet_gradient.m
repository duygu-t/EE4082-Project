clear; clc;

% Elle yazilan gradyani sayisal turevle karsilastirir.
% Buyuk fark, kalmannet_loss.m icindeki geri yayilimda hata demektir.

rng(7);
Np = 4; a = 0.99; T = 6; B = 3; step = 1e-5;
net = kalmannet_init(5);
names = fieldnames(net);
Y = randn(T, B) + 1j*randn(T, B);
H = randn(Np, T, B) + 1j*randn(Np, T, B);
w = [0.5 1 1.5];
modes = {'supervised', 'unsupervised'};

for q = 1:2
    [~, G] = kalmannet_loss(net, Y, H, a, Np, w, modes{q});
    max_err = 0;
    for i = 1:length(names)
        for j = 1:numel(net.(names{i})) % butun agirliklar tek tek
            up = net; up.(names{i})(j) = up.(names{i})(j) + step;
            dn = net; dn.(names{i})(j) = dn.(names{i})(j) - step;
            num = (kalmannet_loss(up, Y, H, a, Np, w, modes{q}) - ...
                   kalmannet_loss(dn, Y, H, a, Np, w, modes{q})) / (2*step);
            max_err = max(max_err, abs(num - G.(names{i})(j)));
        end
    end
    fprintf('%-12s | en buyuk gradyan farki = %.2e\n', modes{q}, max_err);
    assert(max_err < 1e-7, 'Gradyan hatali');
end
disp('Gradyan testi gecti.');
