function fmn = cal_fmn(f, m, n)
% 3.21c

fmn = 0;
[nx, ny] = size(f);
for xx = 1:nx
    for yy = 1:ny
        fmn = fmn + f(xx, yy) * exp(-2i*pi*(m * (xx-1) / nx + n * (yy-1) / ny));
    end
end
fmn = fmn / nx / ny;
end
