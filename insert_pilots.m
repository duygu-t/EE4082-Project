function [x, is_pilot] = insert_pilots(d, Np, pilot)
% PSAM: her Np sembolde bir, blok basina bilinen pilot sembolu ekler
%   P d d d | P d d d | ...   (Np = 4 ornegi)
% d        : veri sembolleri (sutun vektoru)
% x        : pilot eklenmis dizi (sutun vektoru)
% is_pilot : pilot konumlarinda true. Pilotlari cikarmak icin: y(~is_pilot)
%
% Pilotlar bilgi tasimadigi icin kullanilan enerji payi (Np-1)/Np olur.
% Eb/N0'in adil kalmasi icin gurultu hesabinda R yerine R*(Np-1)/Np kullanilmali.

n_data = length(d);
n_total = n_data + ceil(n_data/(Np-1)); % her Np-1 veri sembolune 1 pilot

is_pilot = mod((0:n_total-1).', Np) == 0;
x = zeros(n_total, 1);
x(is_pilot) = pilot;
x(~is_pilot) = d;
end
