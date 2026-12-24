% parameters.m - ortak simülasyon parametreleri

K = 7;                 % kisit uzunlugu
gen = [171 133];       
R = 1/2;               % code rate
tblen = 42;            % traceback length

nBits = 1000;          % cerceve basina bilgi biti
pilot = 1;             % pilot sembolu
Np_list = [4 8 16];    % pilot araliklari

fd_list = [0.005 0.01 0.02];   % normalize Doppler frequencies
Ns = 16;                       % sinus sayisi

EbN0_list = 0:2:20;    % dB
minErr = 100;
minFrameErr = 100;
maxBits = 1e7;  % max no of bits for limiting to code from going to infitity

rng(1);