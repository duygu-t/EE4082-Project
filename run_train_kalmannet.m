clear; clc; close all;

% -------------------------------------------------------------------------
% KalmanNet egitimi: her Doppler hizi ve pilot araligi icin bir supervised
% ve bir unsupervised ag egitir, hepsini kalmannet_nets.mat dosyasina yazar.
% Agirliklar dosyada zaten var; bu script sadece yeniden egitmek icin gerekli.
%
% nets{i_fd, i_Np, i_mode}, i_mode = 1: supervised, 2: unsupervised
% -------------------------------------------------------------------------

parameters;
kalmannet_options;

modes = {'supervised', 'unsupervised'};
nets = cell(length(fd_list), length(Np_list), 2);
history = cell(size(nets));

for i = 1:length(fd_list)
    for j = 1:length(Np_list)
        for m = 1:2
            [nets{i,j,m}, history{i,j,m}] = train_kalmannet(fd_list(i), Np_list(j), modes{m}, opt);
            fprintf('fd = %.3f | Np = %2d | %-12s | son kayip %.4f\n', ...
                fd_list(i), Np_list(j), modes{m}, mean(history{i,j,m}(max(1,end-49):end)));
        end
    end
end

save('kalmannet_nets.mat', 'nets', 'history', 'fd_list', 'Np_list', 'modes', 'opt', '-v7');
