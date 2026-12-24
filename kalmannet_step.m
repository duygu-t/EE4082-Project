function [K, s, m] = kalmannet_step(net, innov, dh, s_prev)
% Kazanc aginin tek adimi (bir pilot). Her sutun ayri bir cercevedir.
% innov  : innovation, y/pilot - h_pred
% dh     : bir onceki pilottaki duzeltme, h_hat - h_pred
% s_prev : GRU'nun onceki gizli durumu (hafiza)
% K      : Kalman kazanci, gercel ve 0 ile 1 arasinda
% m      : ara degerler, sadece egitimdeki geri yayilim icin

sigm = @(v) 1 ./ (1 + exp(-v));

z = [real(innov); imag(innov); real(dh); imag(dh)]; % ag gercel sayilarla calisir
u = sigm(net.Wu*z + net.Uu*s_prev + net.bu);        % update kapisi: hafizanin ne kadari yenilensin
r = sigm(net.Wr*z + net.Ur*s_prev + net.br);        % reset kapisi: gecmisin ne kadari kullanilsin
g = tanh(net.Wg*z + net.Ug*(r.*s_prev) + net.bg);   % aday durum
s = (1-u).*s_prev + u.*g;                           % yeni gizli durum
K = sigm(net.V*s + net.c);

m.z = z; m.u = u; m.r = r; m.g = g; m.s_prev = s_prev; m.s = s;
end
