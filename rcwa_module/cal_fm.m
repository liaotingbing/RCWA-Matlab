function fm = cal_fm(f, m)
% eq3.21a
% f 2D Array
% FFT of X Direction

fm = 0;
nx = size(f, 1);
for xx = 1:nx
    fm = fm + f(xx, :) * exp(-1i*2*pi/nx*m*(xx-1));
end
fm = fm / nx;

end
