% kalmannet_options.m - KalmanNet egitim ayarlari (once parameters.m calismali)

opt.nH = 24;               % GRU birim sayisi
% Egitim cerceveleri cok kisa olursa (orn. 40 pilot) Np = 4'te ag, uzun test
% cercevelerinin sonuna dogru bozuluyor; bu yuzden 640 sembol kullanilir.
opt.nSym = 640;            % egitim cercevesi uzunlugu (sembol, pilotlar dahil)
opt.B = 48;                % adim basina cerceve sayisi (batch)
opt.nIter = 1500;          % egitim adimi
opt.lr = 5e-3;             % baslangic ogrenme hizi
opt.EbN0_range = [0 20];   % dB, tek ag butun SNR araligini gorur
opt.seed = 100;            % egitim tohumu, testlerdeki rng(1)'den farkli
opt.a_rule = 'Np';         % match saved nets: a = J0(2*pi*fd*Np)^(1/Np)
opt.R = R; opt.Ns = Ns; opt.pilot = pilot;
