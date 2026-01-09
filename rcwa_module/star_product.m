

function SAB = star_product(SA , SB)



% function S_AB = s_matrix_star_product(S_A, S_B)
    % S_MATRIX_STAR_PRODUCT 计算两个多端口网络S矩阵的星积（级联乘积）
    % 输入：
    %   S_A: 网络A的S矩阵（N×N，N为端口数）
    %   S_B: 网络B的S矩阵（N×N，需与S_A端口数相同）
    % 输出：
    %   S_AB: 级联后的S矩阵（N×N）
    % 公式对应：
    %   S11^(AB) = S11^A + S12^A * (I - S11^B * S22^A)^(-1) * S11^B * S21^A
    %   S12^(AB) = S12^A * (I - S11^B * S22^A)^(-1) * S12^B
    %   S21^(AB) = S21^B * (I - S22^A * S11^B)^(-1) * S21^A
    %   S22^(AB) = S22^B + S21^B * (I - S22^A * S11^B)^(-1) * S22^A * S12^B
    
    % 提取子矩阵（注：S_A的子块按端口分块，此处默认二端口网络的分块逻辑，多端口需保持分块一致）
    S11_A = SA.S11;   
    S12_A = SA.S12;   
    S21_A = SA.S21;   
    S22_A = SA.S22;   
    
    S11_B = SB.S11; 
    S12_B = SB.S12; 
    S21_B = SB.S21; 
    S22_B = SB.S22; 
    
    % 计算逆矩阵项
    I = eye(size(S11_B));  % 单位矩阵（与S11_B同维度）
    inv_term1 = pinv(I - S11_B * S22_A);  % (I - S11^B * S22^A)^(-1)
    inv_term2 = pinv(I - S22_A * S11_B);  % (I - S22^A * S11^B)^(-1)
    
    % 计算级联后的S矩阵各元素
    S11_AB = S11_A + S12_A * inv_term1 * S11_B * S21_A;
    S12_AB = S12_A * inv_term1 * S12_B;
    S21_AB = S21_B * inv_term2 * S21_A;
    S22_AB = S22_B + S21_B * inv_term2 * S22_A * S12_B;
    
    % 组合为最终的S矩阵
    % S_AB = [S11_AB, S12_AB;
    %         S21_AB, S22_AB];

    SAB.S11 = S11_AB;
    SAB.S12 = S12_AB;
    SAB.S21 = S21_AB;
    SAB.S22 = S22_AB;


% end


end