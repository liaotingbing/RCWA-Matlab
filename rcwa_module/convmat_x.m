function fmn = convmat_x(f, M, N)
% x 方向的介电常数和磁导率的卷积矩阵 erx mrx
% x方向通量连续 x方向inverse rule ， y方向direct rule
% 3.23a
m_order = -floor(M/2):floor(M/2);
n_order = -floor(N/2):floor(N/2);

fmn = zeros(M*N);
inv_f =  f;
flag = zeros(1,size(f,2));
for j = 1:size(f,2)
if ~isscalar(unique(f(:,j)))
    inv_f(:,j)= 1./f(:,j);
    flag(j) = 1 ; 
end
end

flag = logical(flag);

for n = 1:N
    for m = 1:M
        row = m + (n - 1) * M;
        for n_ = 1:N
            for m_ = 1:M
                col = m_ + (n_ - 1) * M;
                inv_fm = cal_fm(inv_f, m_order(m)-m_order(m_));
                inv_fm(flag) = 1./inv_fm(flag);
                fmn(row , col) = cal_fn(inv_fm , n_order(n)-n_order(n_));
            end
        end
    end
end

end
