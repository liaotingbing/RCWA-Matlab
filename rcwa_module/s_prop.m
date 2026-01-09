

function S = s_prop(LAM , d)

% 正向传播exp(-jkz)
% lam = diag(LAM) ; 
% N = length(lam) ;
% S11 = zeros(N) ; 
% S12 = exp(lam*d) ; 
% S12(lam==0) = 1 ;



S11 = zeros(size(LAM));
S12 = expm(+LAM*d);
S22 = zeros(size(LAM));
S21 = expm(+LAM*d);

S.S11 = S11;
S.S12 = S12;
S.S21 = S21;
S.S22 = S22;

end