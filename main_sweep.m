clear; clc; close all;

% -------------------------------------------------------------------------
% Main sweep: all receivers, Doppler rates, pilot spacings, and Eb/N0 values.
% Saves progress to sweep_results.mat after each point (resumable).
% Uses Parallel Computing Toolbox (parfeval) when available; otherwise serial.
% Output arrays: (receiver, i_fd, i_Np, i_EbN0)
% -------------------------------------------------------------------------

parameters;
trellis = poly2trellis(K, gen);

S = load('kalmannet_nets.mat');
assert(isequal(S.fd_list, fd_list) && isequal(S.Np_list, Np_list), ...
    'parameters.m degismis: run_train_kalmannet ile aglari yeniden egitin');
assert(isfield(S.opt, 'a_rule') && strcmp(S.opt.a_rule, 'Np'), 'kalmannet_nets.mat eski surum');

names = {'Known CSI', 'LS', 'KF (1 sembol)', 'KF (Np)', 'KalmanNet (sup.)', 'KalmanNet (unsup.)'};
nRx = length(names);
nFd = length(fd_list); nNp = length(Np_list); nSNR = length(EbN0_list);

cfg.fd_list = fd_list; cfg.Np_list = Np_list; cfg.EbN0_list = EbN0_list;
cfg.nBits = nBits; cfg.minFrameErr = minFrameErr; cfg.maxBits = maxBits;
cfg.ls_mode = 'hold'; % invalidate old sweep_results.mat if LS changes
cfg.nets = S.nets;

results_file = 'sweep_results.mat';
if exist(results_file, 'file')
    old = load(results_file);
    assert(isequal(old.res.cfg, cfg), ...
        'sweep_results.mat baska ayarlarla uretilmis: silin veya adini degistirin');
    res = old.res;
else
    res.cfg = cfg;
    res.names = names;
    res.ber = nan(nRx, nFd, nNp, nSNR);
    res.ber_P0 = nan(nRx, nFd, nNp, nSNR);
    res.nmse = nan(nRx, nFd, nNp, nSNR);
    res.P_avg = nan(nRx, nFd, nNp, nSNR);
    res.frame_err = nan(nRx, nFd, nNp, nSNR);
    res.frame_err_P0 = nan(nRx, nFd, nNp, nSNR);
    res.frames = nan(nFd, nNp, nSNR);
end

% Collect pending points, highest Eb/N0 first (longest jobs first for load balance)
pending = zeros(0, 3);
for k = nSNR:-1:1
    for i = 1:nFd
        for j = 1:nNp
            if isnan(res.frames(i, j, k))
                pending(end+1, :) = [i, j, k]; %#ok<SAGROW>
            end
        end
    end
end

nPending = size(pending, 1);
nTotal = nFd * nNp * nSNR;
nDone = nTotal - nPending;
fprintf('Sweep status: %d/%d completed, %d remaining.\n', nDone, nTotal, nPending);

if nPending == 0
    fprintf('All points already completed.\n');
    return;
end

tStart = tic;
useParallel = license('test', 'Distrib_Computing_Toolbox') && nPending > 1;

if useParallel
    pool = gcp();
    fprintf('Running %d points in parallel on %d workers...\n', nPending, pool.NumWorkers);
    F = repmat(parallel.FevalFuture, nPending, 1);
    for p = 1:nPending
        i = pending(p, 1); j = pending(p, 2); k = pending(p, 3);
        F(p) = parfeval(pool, @sweep_point, 1, ...
            i, j, k, fd_list(i), Np_list(j), EbN0_list(k), ...
            trellis, K, R, tblen, nBits, pilot, Ns, minFrameErr, maxBits, ...
            S.nets{i, j, 1}, S.nets{i, j, 2});
    end
    for p = 1:nPending
        [~, out] = fetchNext(F);
        res.ber(:, out.i, out.j, out.k) = out.ber;
        res.ber_P0(:, out.i, out.j, out.k) = out.ber_P0;
        res.nmse(:, out.i, out.j, out.k) = out.nmse;
        res.P_avg(:, out.i, out.j, out.k) = out.P_avg;
        res.frame_err(:, out.i, out.j, out.k) = out.frame_err;
        res.frame_err_P0(:, out.i, out.j, out.k) = out.frame_err_P0;
        res.frames(out.i, out.j, out.k) = out.frames;
        save(results_file, 'res', '-v7');
        nDone = nDone + 1;
        fprintf('[%2d/%2d | %5.1fs] fd=%.3f Np=%2d Eb/N0=%2d dB (%5d fr) | BER:', ...
            nDone, nTotal, toc(tStart), fd_list(out.i), Np_list(out.j), EbN0_list(out.k), out.frames);
        fprintf(' %.2e', out.ber);
        fprintf('\n');
    end
else
    for p = 1:nPending
        i = pending(p, 1); j = pending(p, 2); k = pending(p, 3);
        out = sweep_point(i, j, k, fd_list(i), Np_list(j), EbN0_list(k), ...
            trellis, K, R, tblen, nBits, pilot, Ns, minFrameErr, maxBits, ...
            S.nets{i, j, 1}, S.nets{i, j, 2});
        res.ber(:, out.i, out.j, out.k) = out.ber;
        res.ber_P0(:, out.i, out.j, out.k) = out.ber_P0;
        res.nmse(:, out.i, out.j, out.k) = out.nmse;
        res.P_avg(:, out.i, out.j, out.k) = out.P_avg;
        res.frame_err(:, out.i, out.j, out.k) = out.frame_err;
        res.frame_err_P0(:, out.i, out.j, out.k) = out.frame_err_P0;
        res.frames(out.i, out.j, out.k) = out.frames;
        save(results_file, 'res', '-v7');
        nDone = nDone + 1;
        fprintf('[%2d/%2d | %5.1fs] fd=%.3f Np=%2d Eb/N0=%2d dB (%5d fr) | BER:', ...
            nDone, nTotal, toc(tStart), fd_list(out.i), Np_list(out.j), EbN0_list(out.k), out.frames);
        fprintf(' %.2e', out.ber);
        fprintf('\n');
    end
end

fprintf('\nDone in %.1fs. Receivers: %s\n', toc(tStart), strjoin(names, ', '));
