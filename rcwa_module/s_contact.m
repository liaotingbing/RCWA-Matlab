function S = s_contact(w1, v1, w2, v2)

% exp(-jkz)
% S21 = 2 * inv(w1 \ w2+v1 \ v2);
% S11 = -(w2 \ w1 + v2 \ v1) \ (w2 \ w1 - v2 \ v1);
% 
% S12 = 2 * inv(w2 \ w1+v2 \ v1);
% S22 = -(w1 \ w2 + v1 \ v2) \ (w1 \ w2 - v1 \ v2);

% exp(+jkz)
S21 = 2 * pinv(w1 \ w2+pinv(v1) * v2) ;
S11 = -pinv(w2 \ w1+pinv(v2) * v1) * (w2 \ w1-pinv(v2) * v1);

S12 = 2 * pinv(w2 \ w1+pinv(v2) * v1);
S22 = -pinv (w1 \ w2 + pinv(v1) * v2) * (w1 \ w2 - pinv(v1) * v2);
 
S.S11 = S11;
S.S12 = S12;
S.S21 = S21;
S.S22 = S22;

end
