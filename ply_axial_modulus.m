function E_ply = ply_axial_modulus(E1_layer, E2_layer, theta_layer, t_layer, G12_layer, nju_layer)
% Modun doc truc hieu dung cua tung lop trong laminate khi chiu luc doc
% truc Nx (Ny = Nxy = 0), theo CLT:
%   eps0 = A^-1 [Nx; 0; 0],  sigma_x,k = (Qbar_k * eps0)_1
%   E_k  = sigma_x,k / eps0_x
% Tong sum(E_k .* t_k) = Ex_lam * t (dung bang modun Gibson eq. 2.25),
% nhung E_k cho biet lop nao (UD 0 do hay +-45) chiu luc nhieu hon, de
% dat dung vi tri ban kinh cua tung lop trong goc bo tron.
n = numel(theta_layer);
Qb = zeros(3,3,n);
A = zeros(3,3);
for i = 1:n
    c = cos(theta_layer(i)); s = sin(theta_layer(i));
    S = [1/E1_layer(i) -nju_layer(i)/E1_layer(i) 0;
         -nju_layer(i)/E1_layer(i) 1/E2_layer(i) 0;
         0 0 1/G12_layer(i)];
    Q = inv(S); Q(:,3) = Q(:,3)*2;
    T = [c^2 s^2 2*c*s; s^2 c^2 -2*c*s; -c*s c*s c^2-s^2];
    Q0 = T\Q*T; Q0(:,3) = Q0(:,3)/2;          % giong laminate.m
    Qb(:,:,i) = Q0;
    A = A + Q0*t_layer(i);
end
eps0 = A \ [1; 0; 0];
E_ply = zeros(1, n);
for i = 1:n
    sig = Qb(:,:,i)*eps0;
    E_ply(i) = sig(1)/eps0(1);
end
end
