function [stiffness, mass] = BernoulliBeam(GDof, numberElements, LElem, EI_y, EI_z, rhoA, GJ, Ip, me, Jv, Jw)
% Dam Euler-Bernoulli uon 2 phuong + xoan St-Venant, 5 bac tu do moi nut:
%   [v, dv/dx, w, dw/dx, theta_x]   (v, w: chuyen vi cua tam cat S)
% Vao (theo phan tu):
%   EI_y : do cung uon cho bac tu do phuong Y (v)  -> EIz_boom
%   EI_z : do cung uon cho bac tu do phuong Z (w)  -> EIy_boom
%   rhoA : khoi luong tren don vi dai [kg/m]
%   GJ   : do cung xoan [N.m^2]
%   Ip   : momen quan tinh khoi luong quanh truc qua tam cat [kg.m]
%   me   : m*e, e = z trong tam khoi luong - z_S [kg]
% Dong nang: T = 1/2 int[ m (v' - e th')^2 + m w'^2 + (Ip - m e^2) th'^2 ]
%   -> ghep quan tinh uon Y - xoan: M_v,th = -me * int(N_v' N_th)
% (diem lech dz so voi truc xoan: chuyen vi Y = -theta*dz, Z = +theta*dy)
%   Jv   : quan tinh quay khi uon phuong Y, int rho (y - y_E)^2 dA [kg.m]
%   Jw   : quan tinh quay khi uon phuong Z, int rho (z - z_E)^2 dA [kg.m]
%   (tuy chon, mac dinh 0) -> them 1/2 int (Jv v_dot'^2 + Jw w_dot'^2) vao
%   dong nang (quan tinh quay Rayleigh), ma tran: J/(30L)*[36 3L -36 3L; ...]
if nargin < 10 || isempty(Jv), Jv = zeros(numberElements,1); end
if nargin < 11 || isempty(Jw), Jw = zeros(numberElements,1); end
mass = zeros(GDof);
stiffness = zeros(GDof);
nd = 5;

for ii = 1:numberElements
    elementDof = (ii-1)*nd + (1:2*nd);
    L = LElem(ii);

    Kb = [12, 6*L, -12, 6*L;
          6*L, 4*L^2, -6*L, 2*L^2;
          -12, -6*L, 12, -6*L;
          6*L, 2*L^2, -6*L, 4*L^2]/L^3;
    Mb = rhoA(ii)*L/420 * [156, 22*L, 54, -13*L;
                           22*L, 4*L^2, 13*L, -3*L^2;
                           54, 13*L, 156, -22*L;
                           -13*L, -3*L^2, -22*L, 4*L^2];
    % quan tinh quay: int N'^T N' dx (Hermite)
    Mr = 1/(30*L) * [36, 3*L, -36, 3*L;
                     3*L, 4*L^2, -3*L, -L^2;
                     -36, -3*L, 36, -3*L;
                     3*L, -L^2, -3*L, 4*L^2];
    Kt = GJ(ii)/L*[1 -1; -1 1];
    Mt = Ip(ii)*L/6*[2 1; 1 2];
    % ghep uon Y - xoan: int(N_hermite' * N_linear) dx (tich phan giai tich)
    C = L/60 * [21, 9;
                3*L, 2*L;
                9, 21;
                -2*L, -3*L];

    iy = [1 2 6 7]; iz = [3 4 8 9]; it = [5 10];
    k_elem = zeros(10); m_elem = zeros(10);
    k_elem(iy,iy) = EI_y(ii)*Kb;   m_elem(iy,iy) = Mb + Jv(ii)*Mr;
    k_elem(iz,iz) = EI_z(ii)*Kb;   m_elem(iz,iz) = Mb + Jw(ii)*Mr;
    k_elem(it,it) = Kt;            m_elem(it,it) = Mt;
    m_elem(iy,it) = -me(ii)*C;     m_elem(it,iy) = -me(ii)*C';

    stiffness(elementDof, elementDof) = stiffness(elementDof, elementDof) + k_elem;
    mass(elementDof, elementDof) = mass(elementDof, elementDof) + m_elem;
end
