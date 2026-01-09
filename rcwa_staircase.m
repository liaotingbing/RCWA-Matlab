clc;
clear;
close all;

%% Add structure
structure = Geometry3D([1; 1]);
% structure.add_Rectangle([0, 0, 0], [1, 1, 1], [1.4^2; 1], 2);
% structure.add_Cylinder([0.2 0.1 0] ,0.3 ,1 ,[1.4+0.2i;1].^2 , 2  );
structure.add_Sphere([0 0 0] ,0.5, [5.4 ; 1].^2 , 2);
%% Glabol Parameters
lambda = 2; % Wavelength (um)
Lx = 2; % Lx (um)
Ly = 1.5; % Ly (um)
ku = 2; % number of x harmonics
kv = ku; % number of y harmonics
theta = 10; % incident angle theta
phi = 50; % incident angle phi
theta = theta + randi([1, 10]) * 1e-12; % avoid singlarity

%% Mesh Grid
nx = 64; % number of x cells
ny = 64; % number of y cells
x = linspace(-Lx/2, Lx/2, nx+1);
y = linspace(-Ly/2, Ly/2, ny+1);
x = movmean(x, 2, "Endpoints", "discard");
y = movmean(y, 2, "Endpoints", "discard");
z = [-1.5,-0.5, -0.25, 0 , 0.25 ,0.5, 1.5];% Slice of Z Grid
eps_position = [z(1), movmean(z, 2, "Endpoints", "discard"), z(end)];% Position of eps 
mat = structure.get_material(x, y, eps_position);
eps = mat(:, :, :, 1);
mu = mat(:, :, :, 2);

%% Boundary eps and mu
eps_bc = [mean(eps(:, :, 1), "all"), mean(eps(:, :, numel(eps_position)), "all")];
mu_bc = [mean(mu(:, :, 1), "all"), mean(mu(:, :, numel(eps_position)), "all")];

%% Calculate Incident Vector
k0 = 2 * pi / lambda;
k_unit = [sind(theta) * cosd(phi); sind(theta) * sind(phi); cosd(theta)];
kinc = k_unit * k0 * real(sqrt(mu_bc(1)*eps_bc(1)));
Tx = 2 * pi / Lx;
Ty = 2 * pi / Ly;

%% Calculate Harmonic
Nu = 2 * ku + 1;
Nv = 2 * kv + 1;
Nh = Nu * Nv;
kx = (kinc(1) + (-ku:ku)' * Tx) / k0 * ones(1, Nv);
ky = ones(Nu, 1) * (kinc(2) + (-kv:kv) * Ty) / k0;
kt2 = kx.^2 + ky.^2;
Kx = diag(kx(:));
Ky = diag(ky(:));
NX = length(x);
NY = length(y);

%% Incidention Zone
Layer{1} = solve_layer(eps_bc(1), mu_bc(1), Kx, Ky, Nu, Nv, [z(1), z(1)]);
fprintf("Solve Incident cell\n")

%% Solve Eigen Mode of Layers
for zz = 2:numel(eps_position) - 1
    fprintf("Solve %d cell\n", zz)
    epsi = eps(:, :, zz);
    mui = mu(:, :, zz);
    bc_points = [z(zz-1), z(zz)];
    Layer{zz} = solve_layer(epsi, mui, Kx, Ky, Nu, Nv, bc_points);
end

%% Transmiition Zone
fprintf("Solve Transmiition cell\n")
Layer{numel(eps_position)} = solve_layer(eps_bc(2), mu_bc(2), Kx, Ky, Nu, Nv, [z(end), z(end)]);

%% Calculate Cantact and Propagate Scattering Matrix
zi = 0;
for zz = 1:numel(eps_position)
    % Prop Matrix
    if zz > 1 && zz < numel(eps_position)
        zi = zi + 1;
        S_matrix{zi} = s_prop(Layer{zz}.LAM, Layer{zz}.thickness*k0);
    end
    % Contact Matrix
    if zz < numel(eps_position)
        zi = zi + 1;
        S_matrix{zi} = s_contact(Layer{zz}.W, Layer{zz}.V, Layer{zz+1}.W, Layer{zz+1}.V);
    end
end

%% Connect S Matrix
SG.S11 = zeros(2*Nh);
SG.S12 = eye(2*Nh);
SG.S21 = eye(2*Nh);
SG.S22 = zeros(2*Nh);
for i = 1:numel(S_matrix)
    SG = star_product(SG, S_matrix{i});
end
S11 = SG.S11;
S21 = SG.S21;

%% Calculate polarization
% https://optics.ansys.com/hc/en-us/articles/4414575008787-RCWA-Solver-Introduction
s = [sind(phi), -cosd(phi), 0]';
p = [cosd(theta) * cosd(phi), cosd(theta) * sind(phi), -sind(theta)]';

%% Center Harmonic
delta_e = zeros(Nh, 1);
delta_e(floor(Nh/2)+1) = 1;
% [S P]
sinc = [[s(1) * delta_e; s(2) * delta_e], [p(1) * delta_e; p(2) * delta_e]];

%% Reflection Zone
Winc = Layer{1}.W;
cinc = Winc \ sinc;
cref = S11 * cinc;
sref = Winc * cref;
sx_ref = sref(1:Nh, :);
sy_ref = sref(Nh+1:2*Nh, :);
Kz_ref = -(sqrt((eps_bc(1))*(mu_bc(1))*eye(Nh)-Kx.^2-Ky.^2));
sz_ref = -(Kz_ref) \ (Kx * sx_ref + Ky * sy_ref);
s_ref2 = abs(sx_ref).^2 + abs(sy_ref).^2 + abs(sz_ref).^2;
R = real(-Kz_ref/mu_bc(1)) / (real(kinc(3)/k0/mu_bc(1))) * s_ref2;
R = reshape(R, Nu, Nv, 2);
Rs_grating = R(:, :, 1);
Rp_grating = R(:, :, 2);
Rs = sum(Rs_grating, "all");
Rp = sum(Rp_grating, "all");
fprintf("Rp=%d\nRs=%d\n", Rp, Rs)

%% Transmiition Zone
ctrn = S21 * cinc;
Wtrn = Layer{end}.W;
strn = Wtrn * ctrn;
sx_trn = strn(1:Nh, :);
sy_trn = strn(Nh+1:2*Nh, :);
Kz_trn = (sqrt(eps_bc(2)*mu_bc(2)*eye(Nh)-Kx.^2-Ky.^2));
sz_trn = -(Kz_trn) \ (Kx * sx_trn + Ky * sy_trn);
s_trn2 = abs(sx_trn).^2 + abs(sy_trn).^2 + abs(sz_trn).^2;
T = real(Kz_trn/mu_bc(2)) / real(kinc(3)/k0/mu_bc(2)) * s_trn2;
T = reshape(T, Nu, Nv, 2);
Ts_grating = T(:, :, 1);
Tp_grating = T(:, :, 2);
Ts = sum(Ts_grating, "all");
Tp = sum(Tp_grating, "all");
fprintf("Tp=%2.6d\nTs=%d\n", Tp, Ts)

