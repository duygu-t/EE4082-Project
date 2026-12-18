clear; clc; close all;

% -------------------------------------------------------------------------
% test_rayleigh_known_csi.m - Rayleigh Kanal + Known CSI Doğrulama Testi
%
% Bu kod, generate_j0_channel.m ile uretilen Rayleigh kanalinda alicinin
% kanali tam bildigi (known CSI) durumu test eder.
% Kodsuz egrinin teorik berfading egrisiyle ortusmesini ve kodlu egrinin
% belirgin kodlama kazanci saglamasini dogrular.
% ------------------------------------------------------------------------

parameters;

trellis = poly2trellis(K, gen);
fd = fd_list(1); % ilk dopler değeriyle test 

ber_uncoded = zeros(size(EbN0_list));  
ber_coded = zeros(size(EbN0_list));

for i = 1:length(EbN0_list)
    ebn0 = 10^(EbN0_list(i)/10);    % dB to linear conversion
    
    s_uncoded=sqrt(1 / (2*ebn0));   
    s_coded= sqrt(1 / (2*R*ebno));
end
