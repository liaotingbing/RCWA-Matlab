function Layer = solve_layer(epsi, mui, Kx, Ky, Nu, Nv , position)

Nh = Nu * Nv;

if isscalar(unique(epsi)) && isscalar(unique(mui))

    erc = unique(epsi);
    mrc = unique(mui);
    % P = [Kx * 1 / (erc) * Ky, mrc * eye(Nh) - Kx * 1 / (erc) * Kx; Ky * 1 / (erc) * Ky - mrc * eye(Nh), -Ky * 1 / (erc) * Kx];
    Q = [Kx * 1 / (mrc) * Ky, erc * eye(Nh) - Kx * 1 / (mrc) * Kx; Ky * 1 / (mrc) * Ky - erc * eye(Nh), -Ky * 1 / (mrc) * Kx];
    % Omega2 = P * Q;

    % [W, LAM2] = eig(Omega2);
    % LAM = sqrt(LAM2);
    % sqrt(Omega2)
    W = eye(2*Nh);
    Kz = (sqrt(erc*mrc-diag(Kx).^2-diag(Ky).^2));
    LAM = 1i * diag([Kz; Kz] );
    % LAM = conj(sqrt(Omega2)/1i) * 1i;
    V = Q * W / (LAM);

    Layer.W = W;
    Layer.V = V;
    Layer.LAM = LAM;


else

    eps_xi = epsi;
    eps_yi = epsi;
    eps_zi = epsi;
    mu_xi = mui;
    mu_yi = mui;
    mu_zi = mui;

    ERZ = convmat_z(eps_zi, Nu, Nv);
    ERY = convmat_z(eps_yi, Nu, Nv);
    ERX = convmat_z(eps_xi, Nu, Nv);
    MRZ = convmat_z(mu_zi, Nu, Nv);
    MRY = convmat_z(mu_yi, Nu, Nv);
    MRX = convmat_z(mu_xi, Nu, Nv);

    inv_ERZ = inv(ERZ)  ;
    inv_MRZ = inv(MRZ) ; 

    P = [Kx * inv_ERZ * Ky, MRY - Kx * inv_ERZ * Kx; Ky * inv_ERZ * Ky - MRX, -Ky * inv_ERZ * Kx];

    Q = [Kx * inv_MRZ * Ky, ERY - Kx * inv_MRZ * Kx; Ky * inv_MRZ * Ky - ERX, -Ky * inv_MRZ * Kx];


    Omega2 = P * Q;

    if rank(Omega2) < size(Omega2,1)
        fprintf("inhomo low rank")
    end

    [W, LAM2] = eig(Omega2);
    LAM = -sqrt(LAM2);
    % LAM = conj(LAM/1i )* 1i ;
    V = Q * W / LAM;

    Layer.W = W;
    Layer.V = V;
    Layer.LAM = LAM;

end

Layer.start_position = position(1) ;
Layer.end_position = position(2) ;
Layer.eps_position = mean(position);
Layer.thickness = position(2) - position(1) ;

end
