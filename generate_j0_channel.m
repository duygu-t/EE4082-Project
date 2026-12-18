function h = generate_j0_channel(N, fm, Ns)
% Autoregressive Modeling for Fading Channel Simulation, Baddour & Beaulieu (2005)
% Eq. (19a)-(19c) ve (20)

n = (0:N-1).';      % sütun vektörü (N x 1)
k = 1:Ns;         % satır vektörü (1 x Ns)

theta = 2*pi*rand - pi;     % 1 tane theta
phi_c = 2*pi*rand(1, Ns) - pi;     % Ns tane phi
phi_s = 2*pi*rand(1, Ns) - pi;     % Ns tane varphi

alpha = (2*pi*k - pi + theta) / (4*Ns); % eq.(20) - 1 x Ns

% n*cos(alpha) doğrudan N x Ns matris verir, satırlar boyunca (2) toplanır
xc = sum(cos(2*pi*fm*n*cos(alpha) + phi_c), 2) / sqrt(Ns); % eq. (19b)
xs = sum(cos(2*pi*fm*n*sin(alpha) + phi_s), 2) / sqrt(Ns); % eq. (19c)

h = xc + 1j*xs;      % eq. (19a)
end

% Gercekci hareketli kanali modelleyip KF'nin varsaydigi AR(1)
% ile gercek J0 arasindaki farki (ve KalmanNet'in katkisini) olcmek icin.
% Her cercevede yeniden cagrilmali (yeni rastgele aci/faz).