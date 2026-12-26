function out = sweep_point(i, j, k, fd, Np, EbN0_dB, trellis, K, R, tblen, nBits, pilot, Ns, minFrameErr, maxBits, net_sup, net_unsup)
% Simulate one (fd, Np, Eb/N0) grid point across all 6 receivers.
% Uses a deterministic per-point RNG seed so parallel and sequential runs match.

nRx = 6;
a = besselj(0, 2*pi*fd);              % 1-symbol correlation
a_Np = besselj(0, 2*pi*fd*Np)^(1/Np); % pilot-spacing correlation

rng(10000*i + 100*j + k);

ebn0 = 10^(EbN0_dB/10);
N0 = 1 / (R * (Np-1)/Np * ebn0); % Es = R*(Np-1)/Np*Eb = 1 (includes pilot energy)
s = sqrt(N0/2);

err = zeros(nRx, 1); err_P0 = zeros(nRx, 1);
fe = zeros(nRx, 1); fe_P0 = zeros(nRx, 1);
se = zeros(nRx, 1); P_sum = zeros(nRx, 1);
h_pow = 0; bits = 0;

while min(fe) < minFrameErr && bits < maxBits
    u = randi([0 1], nBits, 1);
    c = convenc([u; zeros(K-1, 1)], trellis);
    [x, is_pilot] = insert_pilots(1 - 2*c, Np, pilot);
    h = generate_j0_channel(length(x), fd, Ns);
    y = h .* x + s*(randn(size(x)) + 1j*randn(size(x)));

    h_hat = zeros(length(x), nRx); P = zeros(length(x), nRx);
    h_hat(:,1) = h; % Known CSI: P = 0
    [h_hat(:,2), P(:,2)] = estimate_ls(y, is_pilot, pilot); % sample-and-hold LS (P=0)
    [h_hat(:,3), P(:,3)] = estimate_kf(y, is_pilot, pilot, a, N0);
    [h_hat(:,4), P(:,4)] = estimate_kf(y, is_pilot, pilot, a_Np, N0);
    [h_hat(:,5), P(:,5)] = estimate_kalmannet(y, is_pilot, pilot, a_Np, N0, fd, net_sup);
    [h_hat(:,6), P(:,6)] = estimate_kalmannet(y, is_pilot, pilot, a_Np, N0, fd, net_unsup);

    % Strip pilots; evaluate metrics on data symbols only
    y = y(~is_pilot); h = h(~is_pilot);
    h_hat = h_hat(~is_pilot, :); P = P(~is_pilot, :);

    for r = 1:nRx
        m = real(conj(h_hat(:,r)) .* y);
        u_hat = vitdec(m ./ (N0 + P(:,r)), trellis, tblen, 'term', 'unquant'); % Eq. (3)
        e = sum(u ~= u_hat(1:nBits));
        if r == 1 || r == 2
            e_P0 = e; % P = 0 for Known CSI and LS, both metrics match
        else
            u_hat = vitdec(m / N0, trellis, tblen, 'term', 'unquant'); % P = 0
            e_P0 = sum(u ~= u_hat(1:nBits));
        end
        err(r) = err(r) + e;            fe(r) = fe(r) + (e > 0);
        err_P0(r) = err_P0(r) + e_P0;   fe_P0(r) = fe_P0(r) + (e_P0 > 0);
        se(r) = se(r) + sum(abs(h - h_hat(:,r)).^2);
        P_sum(r) = P_sum(r) + sum(P(:,r));
    end
    h_pow = h_pow + sum(abs(h).^2);
    bits = bits + nBits;
end

out.i = i; out.j = j; out.k = k;
out.ber = err / bits;
out.ber_P0 = err_P0 / bits;
out.nmse = se / h_pow;
out.P_avg = P_sum / (bits/nBits * length(h));
out.frame_err = fe;
out.frame_err_P0 = fe_P0;
out.frames = bits / nBits;
end
