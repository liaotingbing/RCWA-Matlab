function fmn = convmat_y(f, M, N)
% 计算Y方向eps mu的卷积矩阵
% Y方向通量连续
% X direct rule
% Y inverse rule

m_order = -floor(M/2):floor(M/2);
n_order = -floor(N/2):floor(N/2);

fmn = zeros(M*N);
inv_f =f;
flag = zeros(size(f,1),1);
for i = 1:size(f,1)
if ~isscalar(unique(f(i,:)))
    inv_f(i,:)= 1./f(i,:);
    flag(i) = 1 ; 
end
end

flag = logical(flag);

for n = 1:N
    for m = 1:M
        row = m + (n - 1) * M;
        for n_ = 1:N
            for m_ = 1:M
                col = m_ + (n_ - 1) * M;
                inv_fn = cal_fn(inv_f, n_order(n)-n_order(n_));
                inv_fn(flag) = 1 ./ inv_fn(flag);
                fmn(row, col) = cal_fm(inv_fn, m_order(m)-m_order(m_));
            end
        end
    end
end

end
