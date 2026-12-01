function C = corner_annulus(yp, zp, t_ply, E_ply, rho_ply, y0, z0)
% Tinh chinh xac cac dac trung cua mot goc bo tron, coi la hinh vanh khan
% (quat tron) xep lop, thay cho cach "chieu dai mat ngoai x chieu day".
%
% Vao:
%   yp, zp   : toa do cac diem tren mat NGOAI (OML) cua goc, 1 x np (m)
%              (diem dau va diem cuoi la 2 diem tiep tuyen voi canh phang)
%   t_ply    : chieu day tung lop, thu tu TU MAT NGOAI VAO TRONG (m)
%   E_ply    : modun doc truc hieu dung cua tung lop trong laminate (Pa),
%              tinh boi ply_axial_modulus.m (sum(E_ply.*t_ply) = Ex*t)
%   rho_ply  : khoi luong rieng tung lop (kg/m^3)
%   y0, z0   : diem tham chieu de tinh momen (tranh sai so lam tron)
%
% Ra (moi truong la 1 x (np-1), ung voi tung phan tu giua 2 diem lien tiep):
%   C.A   : dien tich hinh hoc                      [m^2]
%   C.EA  : int(E dA)                               [N]
%   C.Sy  : int(E (y-y0) dA),  C.Sz: int(E (z-z0) dA)
%   C.Iyy : int(E (y-y0)^2 dA), C.Izz: int(E (z-z0)^2 dA)
%   C.m   : int(rho dA)  (kg/m),  C.mz: int(rho (z-z0) dA)
%   C.R, C.yc, C.zc : ban kinh ngoai va tam cung (khop duong tron)
%   C.r_in: ban kinh trong = max(R - t, 0)
%   C.lost: ty le chieu day xep lop khong con cho, max(0, 1 - R/t)
%
% Cong thuc cho mot quat vanh khan [ri, ro] x [p1, p2] quanh tam (yc, zc):
%   A           = (ro^2 - ri^2)/2 * (p2 - p1)
%   int(y-yc)   = (ro^3 - ri^3)/3 * (sin p2 - sin p1)
%   int(z-zc)   = -(ro^3 - ri^3)/3 * (cos p2 - cos p1)
%   int(y-yc)^2 = (ro^4 - ri^4)/4 * [p/2 + sin(2p)/4]_p1^p2
%   int(z-zc)^2 = (ro^4 - ri^4)/4 * [p/2 - sin(2p)/4]_p1^p2

yp = yp(:)'; zp = zp(:)';
ne = numel(yp) - 1;
z_ = zeros(1, ne);
C = struct('A',z_,'EA',z_,'Sy',z_,'Sz',z_,'Iyy',z_,'Izz',z_,'m',z_,'mz',z_, ...
           'R',0,'yc',0,'zc',0,'r_in',0,'lost',0);
if sum(hypot(diff(yp), diff(zp))) < 1e-9
    return                                   % goc suy bien (chieu dai 0)
end

% khop duong tron (least squares): y^2 + z^2 = 2a y + 2b z + c
M = [2*yp(:) 2*zp(:) ones(numel(yp),1)];
s = M \ (yp(:).^2 + zp(:).^2);
yc = s(1); zc = s(2); R = sqrt(s(3) + yc^2 + zc^2);
C.R = R; C.yc = yc; C.zc = zc;

% goc cua tung diem quanh tam (lien tuc)
p = unwrap(atan2(zp - zc, yp - yc));
p1 = p(1:end-1); p2 = p(2:end);
% chieu quay: lay tich phan voi dp > 0 (doi dau neu can, dien tich luon duong)
sgn = sign(p(end) - p(1)); if sgn == 0, sgn = 1; end

dy0 = yc - y0; dz0 = zc - z0;
t_cum = [0 cumsum(t_ply(:)')];
for k = 1:numel(t_ply)
    ro = max(R - t_cum(k), 0);
    ri = max(R - t_cum(k+1), 0);
    if ro <= ri, continue, end
    a2 = (ro^2 - ri^2)/2; a3 = (ro^3 - ri^3)/3; a4 = (ro^4 - ri^4)/4;
    A   = sgn*a2*(p2 - p1);
    Iy1 = sgn*a3*(sin(p2) - sin(p1));               % int(y - yc)
    Iz1 = -sgn*a3*(cos(p2) - cos(p1));              % int(z - zc)
    Iy2 = sgn*a4*((p2 - p1)/2 + (sin(2*p2) - sin(2*p1))/4);   % int(y-yc)^2
    Iz2 = sgn*a4*((p2 - p1)/2 - (sin(2*p2) - sin(2*p1))/4);   % int(z-zc)^2
    Sy  = Iy1 + dy0*A;                              % int(y - y0)
    Sz  = Iz1 + dz0*A;                              % int(z - z0)
    Syy = Iy2 + 2*dy0*Iy1 + dy0^2*A;                % int(y - y0)^2
    Szz = Iz2 + 2*dz0*Iz1 + dz0^2*A;                % int(z - z0)^2
    C.A   = C.A   + A;
    C.EA  = C.EA  + E_ply(k)*A;
    C.Sy  = C.Sy  + E_ply(k)*Sy;
    C.Sz  = C.Sz  + E_ply(k)*Sz;
    C.Iyy = C.Iyy + E_ply(k)*Syy;
    C.Izz = C.Izz + E_ply(k)*Szz;
    C.m   = C.m   + rho_ply(k)*A;
    C.mz  = C.mz  + rho_ply(k)*Sz;
end
t_tot = t_cum(end);
C.r_in = max(R - t_tot, 0);
C.lost = max(0, 1 - R/t_tot);    % phan chieu day khong con cho (t > R)
end
