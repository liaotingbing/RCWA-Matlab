function fmn= convmat_z(f, M, N)
% 计算z向分量的卷积矩阵
% 3.27a 3.27b
% x y 采用直接规则
% M N x y 方向谐波数

m_order = -floor(M/2):floor(M/2);
n_order = -floor(N/2):floor(N/2);

fmn = zeros(M*N);

for n = 1:N
    for m = 1:M
        row = m + (n - 1) * M;
        for n_ = 1:N
            for m_ = 1:M
                col = m_ + (n_ - 1) * M;
                fmn(row, col) = cal_fmn(f , m_order(m)-m_order(m_), n_order(n)-n_order(n_));
            end
        end
    end
end


end
