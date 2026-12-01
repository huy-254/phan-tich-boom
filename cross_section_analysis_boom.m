% Phan tich mat cat thu ii cua boom (script, goi trong vong lap cua main_boom)
% Vao: y_coord, z_coord (1x16, m, toa do global), x_coord(ii), cac tham so
%      trong main_boom.
% Ra : m_boom(ii), m_rib_node(ii), z_E(ii), EIy_boom(ii), EIz_boom(ii),
%      f_skin_*(ii,:), xoan: z_S(ii), GJ_boom(ii), Ip_boom(ii), e_boom(ii),
%      Ip_rib_node(ii), em_rib_node(ii), Jv_rib_node(ii), Jw_rib_node(ii), ...

%% 1. Xep lop theo vung (KV3 o doan duoi, KV1 gan canh va doan mui)
if x_coord(ii) > x_KV3
    %KV3: 14woven
    stack = '[par_woven*ones(1,28)]';
    theta_layer_skin = repmat([pi/4 -pi/4], 1, 14);

    %KV3 (corner): 1woven/3(woven+4UD)/2woven
    stack_corner = '[par_woven*ones(1,2) repmat([par_woven*ones(1,2) par_UD*ones(1,4)], 1, 3) par_woven*ones(1,4)]';
    theta_layer_skin_corner = [pi/4 -pi/4 repmat([pi/4 -pi/4 0 0 0 0], 1, 3) pi/4 -pi/4 pi/4 -pi/4];

elseif x_coord(ii) > x_KV1
    %KV2: 1woven/F5/1woven
    stack = '[par_woven*ones(1,2) par_core par_woven*ones(1,2)]';
    theta_layer_skin = [pi/4 -pi/4 0 pi/4 -pi/4];
    t_core = 0.005;

    % KV2 (corner): 1woven/3(woven+4UD)/2woven
    stack_corner = '[par_woven*ones(1,2) repmat([par_woven*ones(1,2) par_UD*ones(1,4)], 1, 3) par_woven*ones(1,4)]';
    theta_layer_skin_corner = [pi/4 -pi/4 repmat([pi/4 -pi/4 0 0 0 0], 1, 3) pi/4 -pi/4 pi/4 -pi/4];

else
    %KV1: 1woven/F5/1woven
    stack = '[par_woven*ones(1,2) par_core par_woven*ones(1,2)]';
    theta_layer_skin = [pi/4 -pi/4 0 pi/4 -pi/4];
    t_core = 0.005;

    % KV1 (corner): 1woven/10(woven+UD)/2woven  (thu tu tu mat ngoai vao trong)
    stack_corner = '[par_woven*ones(1,2) repmat([par_woven*ones(1,2) par_UD], 1, 10) par_woven*ones(1,4)]';
    theta_layer_skin_corner = [pi/4 -pi/4 repmat([pi/4 -pi/4 0], 1, 10) pi/4 -pi/4 pi/4 -pi/4];
end

E1_layer_skin = eval(strrep(stack, 'par', 'E1'));
E2_layer_skin = eval(strrep(stack, 'par', 'E2'));
G12_layer_skin = eval(strrep(stack, 'par', 'G12'));
nju_layer_skin = eval(strrep(stack, 'par', 'nju12'));
rho_layer_skin = eval(strrep(stack, 'par', 'rho'));
E1_tens_layer_strength_skin = eval(strrep(stack, 'par', 'sL_tens'));
E1_compr_layer_strength_skin = eval(strrep(stack, 'par', 'sL_compr'));
E2_tens_layer_strength_skin = eval(strrep(stack, 'par', 'sT_tens'));
E2_compr_layer_strength_skin = eval(strrep(stack, 'par', 'sT_compr'));
G12_layer_strength_skin = eval(strrep(stack, 'par', 'sLT'));
t_layer_skin = eval(strrep(stack, 'par', 't'));
t_skin = sum(t_layer_skin);

% laminate properties of skin (CLT)
[A_lam_skin, D_lam_skin] = laminate(E1_layer_skin, E2_layer_skin, theta_layer_skin, t_layer_skin, ...
    G12_layer_skin, nju_layer_skin, 0);
Q_lam_skin = A_lam_skin/t_skin;
S_lam_skin = inv(Q_lam_skin);
Ex_skin = 1/S_lam_skin(1,1); % Gibson Eq. 2.25
Ey_skin = 1/S_lam_skin(2,2);
G_skin = 1/S_lam_skin(3,3);

% skin corner
E1_layer_skin_corner = eval(strrep(stack_corner, 'par', 'E1'));
E2_layer_skin_corner = eval(strrep(stack_corner, 'par', 'E2'));
G12_layer_skin_corner = eval(strrep(stack_corner, 'par', 'G12'));
nju_layer_skin_corner = eval(strrep(stack_corner, 'par', 'nju12'));
rho_layer_skin_corner = eval(strrep(stack_corner, 'par', 'rho'));
E1_tens_layer_strength_skin_corner = eval(strrep(stack_corner, 'par', 'sL_tens'));
E1_compr_layer_strength_skin_corner = eval(strrep(stack_corner, 'par', 'sL_compr'));
E2_tens_layer_strength_skin_corner = eval(strrep(stack_corner, 'par', 'sT_tens'));
E2_compr_layer_strength_skin_corner = eval(strrep(stack_corner, 'par', 'sT_compr'));
G12_layer_strength_skin_corner = eval(strrep(stack_corner, 'par', 'sLT'));
t_layer_skin_corner = eval(strrep(stack_corner, 'par', 't'));
t_skin_corner = sum(t_layer_skin_corner);

[A_lam_skin_corner, D_lam_skin_corner] = laminate(E1_layer_skin_corner, E2_layer_skin_corner, theta_layer_skin_corner, t_layer_skin_corner, ...
    G12_layer_skin_corner, nju_layer_skin_corner, 0);
Q_lam_skin_corner = A_lam_skin_corner/t_skin_corner;
S_lam_skin_corner = inv(Q_lam_skin_corner);
Ex_skin_corner = 1/S_lam_skin_corner(1,1); % Gibson Eq. 2.25
Ey_skin_corner = 1/S_lam_skin_corner(2,2);
G_skin_corner = 1/S_lam_skin_corner(3,3);

%% 2. Hinh hoc cac phan tu thanh mong (nua mat cat, 15 phan tu)
dy = diff(y_coord);
dz = diff(z_coord);
ele_length = sqrt(dy.^2 + dz.^2);
ym = 0.5*(y_coord(1:end-1) + y_coord(2:end));
zm = 0.5*(z_coord(1:end-1) + z_coord(2:end));
id_skin = [1 8 15];                 % canh tren, thanh ben, canh duoi
id_corner = [2:7 9:14];             % goc tren, goc duoi
t_e = zeros(1,15);   t_e(id_skin) = t_skin;   t_e(id_corner) = t_skin_corner;
mA_skin = sum(rho_layer_skin.*t_layer_skin);            % kg/m^2

% phap tuyen huong ra ngoai cua tung phan tu, dung de dich mat giua lop
z_ctr = 0.5*(max(z_coord) + min(z_coord));
nvec = [dz; -dy]./ele_length;
nvec(:, ele_length < 1e-12) = 0;
sgn = sign((ym - Yc).*nvec(1,:) + (zm - z_ctr).*nvec(2,:));
sgn(sgn == 0) = 1;
ym_o = ym + offset_skin*0.5*t_e.*sgn.*nvec(1,:);
zm_o = zm + offset_skin*0.5*t_e.*sgn.*nvec(2,:);

% dien tich mien kin bao boi mat ngoai cua vo (ca mat cat: nua trong 1..16
% + nua doi xung 15..2), dung cho rib
A_rib = polyarea([y_coord, 2*Yc - y_coord(15:-1:2)], [z_coord, z_coord(15:-1:2)]);

% dac trung tung phan tu, lay momen quanh diem tham chieu (Yc, z_ctr):
%   EA_e = int(E dA), Sy_e = int(E (y-Yc)), Sz_e = int(E (z-z_ctr)),
%   Iyy_e = int(E (y-Yc)^2), Izz_e = int(E (z-z_ctr)^2), m_e = int(rho dA)
EA_e = zeros(1,15); Sy_e = EA_e; Sz_e = EA_e; Iyy_e = EA_e; Izz_e = EA_e; m_e = EA_e; mz_e = EA_e;
% canh phang (vo tren, thanh ben, vo duoi): dai mong, dien tich = chieu dai x t,
% tam lech vao trong t/2
isk = id_skin;
EA_e(isk)  = Ex_skin*t_e(isk).*ele_length(isk);
Sy_e(isk)  = EA_e(isk).*(ym_o(isk) - Yc);
Sz_e(isk)  = EA_e(isk).*(zm_o(isk) - z_ctr);
Iyy_e(isk) = EA_e(isk).*((ym_o(isk) - Yc).^2 + dy(isk).^2/12);
Izz_e(isk) = EA_e(isk).*((zm_o(isk) - z_ctr).^2 + dz(isk).^2/12);
m_e(isk)   = mA_skin*ele_length(isk);
mz_e(isk)  = m_e(isk).*(zm_o(isk) - z_ctr);
% goc bo tron (ban kinh nho, xep lop day): quat vanh khan xep lop, ban kinh
% ngoai R khop tu mat IGES, trong R - t, tich phan chinh xac tung lop
E_ply_c = ply_axial_modulus(E1_layer_skin_corner, E2_layer_skin_corner, ...
    theta_layer_skin_corner, t_layer_skin_corner, G12_layer_skin_corner, nju_layer_skin_corner);
for ic = 1:2    
    if ic == 1, ip = 2:8; ie = 2:7; else, ip = 9:15; ie = 9:14; end
    Cn = corner_annulus(y_coord(ip), z_coord(ip), t_layer_skin_corner, E_ply_c, ...
        rho_layer_skin_corner, Yc, z_ctr);
    EA_e(ie) = Cn.EA;  Sy_e(ie) = Cn.Sy;  Sz_e(ie) = Cn.Sz;
    Iyy_e(ie) = Cn.Iyy; Izz_e(ie) = Cn.Izz; m_e(ie) = Cn.m; mz_e(ie) = Cn.mz;
    R_corner(ii, ic) = Cn.R;  r_in_corner(ii, ic) = Cn.r_in;  lost_corner(ii, ic) = Cn.lost; %#ok<SAGROW> preallocate trong main_boom
end

%% 3. Phan bo khoi luong
m_skin = 2*sum(m_e(id_skin));
m_skin_corner = 2*sum(m_e(id_corner));
m_boom(ii) = m_skin + m_skin_corner;

% rib: khoi luong tren 1 m^2 cua cac rib tai nut (khong tinh 2 vach tai diem
% ngam); khoi luong rib m_rib_node = mA_rib_node*A_rib tinh o muc 4b
k_rib = find(idx_rib == ii & ~rib_fixed);
for k = k_rib(:)'
    if abs(x_rib_boom(k) - x_ribC) < 1e-4
        % rib C: 2woven/F20/2woven
        t_core = 0.02;
    else
        % rib con lai: 2woven/F10/2woven
        t_core = 0.01;
    end
    stack_rib = '[par_woven*ones(1,4) par_core par_woven*ones(1,4)]';
    rho_layer_rib = eval(strrep(stack_rib, 'par', 'rho'));
    t_layer_rib = eval(strrep(stack_rib, 'par', 't'));
    mA_rib_node(ii) = mA_rib_node(ii) + sum(rho_layer_rib.*t_layer_rib);   %#ok<SAGROW> [kg/m^2], preallocate trong main_boom
end

% toa do trong tam khoi luong cua vo
x_c(ii) = x_coord(ii);
y_c(ii) = Yc;
z_c(ii) = z_ctr + sum(mz_e)/sum(m_e);

%% 4. Tam uon va do cung uon (trong so theo modun)
y_E = Yc;                                % doi xung qua Y = Yc
EA_boom(ii) = 2*sum(EA_e);
z_E(ii) = z_ctr + sum(Sz_e)/sum(EA_e);
dzE = z_E(ii) - z_ctr;

% modun chong uon theo truc y (uon trong mat phang dung, phuong Z):
%   int E (z - zE)^2 = int E (z-z_ctr)^2 - 2 dzE int E (z-z_ctr) + dzE^2 EA
EIy_boom(ii) = 2*(sum(Izz_e) - 2*dzE*sum(Sz_e) + dzE^2*sum(EA_e));
% modun chong uon theo truc z (uon trong mat phang ngang, phuong Y)
EIz_boom(ii) = 2*sum(Iyy_e);

%% 4b. Xoan: tam cat z_S, do cung xoan GJ (Bredt-Batho, 1 o kin) va
%      momen quan tinh khoi luong quanh truc di qua tam cat
% Duong trung binh cua vo: dich cac nut vao trong t/2 theo phap tuyen trung
% binh cua 2 phan tu ke nhau (cung quy uoc offset_skin nhu ym_o, zm_o).
nrm = sgn.*nvec;                                % phap tuyen ra ngoai, 2x15
len_ok = ele_length > 1e-12;
y_mid = zeros(1,16); z_mid = zeros(1,16);
for k = 1:16
    adj = [k-1, k]; adj = adj(adj >= 1 & adj <= 15);
    adj = adj(len_ok(adj));
    nk = sum(nrm(:,adj), 2); nk = nk/max(norm(nk), 1e-12);
    tk = mean(t_e(adj));
    y_mid(k) = y_coord(k) + offset_skin*0.5*tk*nk(1);
    z_mid(k) = z_coord(k) + offset_skin*0.5*tk*nk(2);
end
y_mid([1 16]) = Yc;                             % 2 diem tren mat doi xung
% vong kin: nua trong (1..16) + nua doi xung (15..1), 30 phan tu
Yl = [y_mid, 2*Yc - y_mid(15:-1:1)];
Zl = [z_mid, z_mid(15:-1:1)];
L_mid = hypot(diff(y_mid), diff(z_mid));        % chieu dai duong trung binh, 1x15
G_e = zeros(1,15); G_e(id_skin) = G_skin; G_e(id_corner) = G_skin_corner;
Gt_h = G_e.*t_e;                                % do cung cat mang [N/m]
Et_h = EA_e./max(L_mid, 1e-12);                 % do cung doc truc tren 1 m chu vi
mpl_h = m_e./max(L_mid, 1e-12);                 % khoi luong tren 1 m chu vi
Gt_l = [Gt_h, fliplr(Gt_h)]; Et_l = [Et_h, fliplr(Et_h)]; mpl_l = [mpl_h, fliplr(mpl_h)];
% chia moi phan tu thanh ns doan de tich phan dong cat
ns = 20;
q = 0; Sq = 0; Sds = 0;
n_seg = 30*ns;                                  % so doan toi da (30 phan tu x ns)
yy = zeros(1,n_seg); zz = zeros(1,n_seg); dss = zeros(1,n_seg);
tyy = zeros(1,n_seg); tzz = zeros(1,n_seg); qq = zeros(1,n_seg); mm = zeros(1,n_seg);
j = 0;                                          % so doan da dung
for e = 1:30
    Le = hypot(Yl(e+1)-Yl(e), Zl(e+1)-Zl(e));
    if Le < 1e-12, continue, end
    ty = (Yl(e+1)-Yl(e))/Le; tz = (Zl(e+1)-Zl(e))/Le;
    for k = 1:ns
        s = (k - 0.5)/ns;
        y_s = Yl(e) + s*(Yl(e+1)-Yl(e)); z_s = Zl(e) + s*(Zl(e+1)-Zl(e));
        ds = Le/ns;
        dq = -Et_l(e)*(y_s - Yc)*ds;            % dong cat ho (Vy, chua chia EIz)
        q_m = q + 0.5*dq; q = q + dq;
        j = j + 1;
        yy(j) = y_s; zz(j) = z_s; dss(j) = ds;
        tyy(j) = ty; tzz(j) = tz; qq(j) = q_m; mm(j) = mpl_l(e)*ds;
        Sds = Sds + ds/Gt_l(e);
        Sq = Sq + q_m*ds/Gt_l(e);
    end
end
% bo cac o khong dung (phan tu co chieu dai 0 bi bo qua)
yy = yy(1:j); zz = zz(1:j); dss = dss(1:j);
tyy = tyy(1:j); tzz = tzz(1:j); qq = qq(1:j); mm = mm(1:j);
qq = qq - Sq/Sds;                               % dong kin: goc xoan do Vy = 0
Fy_q = sum(qq.*tyy.*dss); Fz_q = sum(qq.*tzz.*dss);
Mx_q = sum(qq.*((yy - Yc).*tzz - (zz - z_ctr).*tyy).*dss);
z_S(ii) = z_ctr - Mx_q/Fy_q;                    % tam cat (tren mat doi xung Y = Yc)
A_m = polyarea(Yl, Zl);                         % dien tich bao boi duong trung binh
GJ_boom(ii) = 4*A_m^2/Sds;                      % Bredt-Batho
Ip_boom(ii) = sum(mm.*((yy - Yc).^2 + (zz - z_S(ii)).^2));   % [kg.m] quanh truc qua S
e_boom(ii) = z_c(ii) - z_S(ii);                 % lech trong tam khoi luong so voi tam cat
% quan tinh quay cua vo khi uon (quay quanh truc trung hoa y = Yc, z = z_E)
Jv_boom(ii) = sum(mm.*(yy - Yc).^2);             % [kg.m] uon phuong Y
Jw_boom(ii) = sum(mm.*(zz - z_E(ii)).^2);        % [kg.m] uon phuong Z
if abs(Fz_q) > 1e-6*abs(Fy_q)
    warning('Mat cat %d: hop luc dong cat Fz khac 0 (%.3g)', ii, Fz_q/Fy_q);
end
% rib: tam phang lap kin mat cat (mat ngoai, dien tich A_rib), momen quan
% tinh cuc quanh S (nut khong co rib: mA_rib_node = 0 -> cac dai luong = 0)
% tich phan tren da giac theo cong thuc shoelace, goc toa do tai (Yc, z_S)
Y_rib = [y_coord, 2*Yc - y_coord(15:-1:2)] - Yc;
Z_rib = [z_coord, z_coord(15:-1:2)] - z_S(ii);
Y_rib2 = circshift(Y_rib, -1); Z_rib2 = circshift(Z_rib, -1);
c_rib = Y_rib.*Z_rib2 - Y_rib2.*Z_rib;
s_dir = sign(sum(c_rib));                          % chieu duyet da giac (+1: nguoc chieu kim dong ho)
J_rib = (sum((Y_rib.^2 + Y_rib.*Y_rib2 + Y_rib2.^2).*c_rib) + ...
         sum((Z_rib.^2 + Z_rib.*Z_rib2 + Z_rib2.^2).*c_rib))/12/s_dir;   % [m^4] mo men quan tinh cuc quanh S
z_rib = sum((Z_rib + Z_rib2).*c_rib)/(6*s_dir*A_rib);      % trong tam rib so voi S
m_rib_node(ii) = mA_rib_node(ii)*A_rib;        % [kg] khoi luong rib tap trung tai nut
Ip_rib_node(ii) = mA_rib_node(ii)*J_rib;
em_rib_node(ii) = m_rib_node(ii)*z_rib;
% quan tinh quay cua rib khi uon (tam phang trong mat Y-Z quay quanh
% truc nam trong mat phang cua no): diem (y,z) dich doc truc
% u = -(y - Yc)*v' (uon Y, quay quanh truc trung hoa y = Yc)
% u = -(z - z_E)*w' (uon Z, quay quanh truc trung hoa z = z_E)
Z_rib_E = Z_rib + z_S(ii) - z_E(ii); Z_rib_E2 = circshift(Z_rib_E, -1);   % z - z_E
c_rib_E = Y_rib.*Z_rib_E2 - Y_rib2.*Z_rib_E;                        % tich cheo voi goc (Yc, z_E)
Jv_rib_node(ii) = mA_rib_node(ii)*sum((Y_rib.^2 + Y_rib.*Y_rib2 + Y_rib2.^2).*c_rib)/12/s_dir;
Jw_rib_node(ii) = mA_rib_node(ii)*sum((Z_rib_E.^2 + Z_rib_E.*Z_rib_E2 + Z_rib_E2.^2).*c_rib_E)/12/s_dir;

%% 5. Ung suat phap (luc ngang Fy -> uon quanh truc z)
kapa_y = M_b(ii)/EIz_boom(ii); % do cong
max_sigma_skin_up = kapa_y*Ex_skin*abs(y_coord(2)-y_E);
max_sigma_skin_low = kapa_y*Ex_skin*abs(y_coord(15)-y_E);
max_sigma_skin_side = kapa_y*Ex_skin*max(abs(y_coord(8:9)-y_E));
max_sigma_skin_corner_u = kapa_y*Ex_skin_corner*max(abs(y_coord(2:8)-y_E));  % goc tren
max_sigma_skin_corner_l = kapa_y*Ex_skin_corner*max(abs(y_coord(9:15)-y_E)); % goc duoi

%% 6. Dong cat (ly tuong hoa boom tai goc tren, nhu code cu)
% khoang cach toi truc trung hoa (Y = Yc) cua: goc tren, goc duoi
% (goc: EA va vi tri trong tam lay tu tich phan o muc 2, dung ca 2 cach tinh)
EA_cu = sum(EA_e(2:7));  EA_cl = sum(EA_e(9:14));
if EA_cu > 0
    d_u = abs(sum(Sy_e(2:7))/EA_cu);
else
    d_u = abs(y_coord(8) - y_E);     % du phong: goc tren co chieu dai 0
end
d_l = abs(sum(Sy_e(9:14))/EA_cl);
% dien tich boom tuong duong (Megson: B = t*b/6*(2 + sigma2/sigma1))
B_u = EA_cu + ...
    Ex_skin*t_skin*ele_length(1)*2/6*(2-1) + ...
    Ex_skin*t_skin*ele_length(8)/6*(2 + d_l/d_u);
q_b = Fy_shear(ii)/EIz_boom(ii)*B_u*d_u;

% khoang cach tu diem dat luc (y_E, z_load) den canh ben 89
vect_89 = [y_coord(9)-y_coord(8), z_coord(9)-z_coord(8)];
vect_8E = [y_E-y_coord(8), z_load-z_coord(8)];
cos_alpha_E89 = dot(vect_8E, vect_89)/(norm(vect_89)*norm(vect_8E));
alpha_E89 = acos(cos_alpha_E89);
E8 = norm(vect_8E);
L = E8*sin(alpha_E89);

% shear flow q_s0 tu can bang moment (Bredt: dien tich bao boi duong trung
% binh cua vo A_m, giong phan tinh GJ o muc 4b)
q_s0 = -2*q_b*L*norm(vect_89)/2/A_m;

% shear flow tong
q_skin_up = q_s0;
q_skin_low = q_skin_up;
q_skin_side = q_b + q_s0;
q = [q_skin_up/t_skin, q_skin_side/t_skin];
[max_shear_skin, I] = max(abs(q));
max_shear_skin = max_shear_skin*sign(q(I));

% shear stress
shear_skin_up = q_skin_up/t_skin;
shear_skin_low = shear_skin_up;
shear_skin_side = q_skin_side/t_skin;
shear_skin_corner_u = max_shear_skin*t_skin/t_skin_corner;
shear_skin_corner_l = shear_skin_corner_u;

%% 7. Kiem tra ben Tsai-Hill (lay max cho ca 2 dau cua sigma va tau,
%     tuc la ca 2 phia keo/nen cua mat cat)
f_skin_up(ii, 1:length(E1_layer_skin)) = THstrength_max(E1_layer_skin, E2_layer_skin, theta_layer_skin, G12_layer_skin, ...
    nju_layer_skin, E1_tens_layer_strength_skin, E2_tens_layer_strength_skin, E1_compr_layer_strength_skin, ...
    E2_compr_layer_strength_skin, G12_layer_strength_skin, Q_lam_skin, max_sigma_skin_up, shear_skin_up);
f_skin_low(ii, 1:length(E1_layer_skin)) = THstrength_max(E1_layer_skin, E2_layer_skin, theta_layer_skin, G12_layer_skin, ...
    nju_layer_skin, E1_tens_layer_strength_skin, E2_tens_layer_strength_skin, E1_compr_layer_strength_skin, ...
    E2_compr_layer_strength_skin, G12_layer_strength_skin, Q_lam_skin, max_sigma_skin_low, shear_skin_low);
f_skin_side(ii, 1:length(E1_layer_skin)) = THstrength_max(E1_layer_skin, E2_layer_skin, theta_layer_skin, G12_layer_skin, ...
    nju_layer_skin, E1_tens_layer_strength_skin, E2_tens_layer_strength_skin, E1_compr_layer_strength_skin, ...
    E2_compr_layer_strength_skin, G12_layer_strength_skin, Q_lam_skin, max_sigma_skin_side, shear_skin_side);
f_skin_corner_u(ii, 1:length(E1_layer_skin_corner)) = THstrength_max(E1_layer_skin_corner, E2_layer_skin_corner, ...
    theta_layer_skin_corner, G12_layer_skin_corner, nju_layer_skin_corner, E1_tens_layer_strength_skin_corner, ...
    E2_tens_layer_strength_skin_corner, E1_compr_layer_strength_skin_corner, E2_compr_layer_strength_skin_corner, ...
    G12_layer_strength_skin_corner, Q_lam_skin_corner, max_sigma_skin_corner_u, shear_skin_corner_u);
f_skin_corner_l(ii, 1:length(E1_layer_skin_corner)) = THstrength_max(E1_layer_skin_corner, E2_layer_skin_corner, ...
    theta_layer_skin_corner, G12_layer_skin_corner, nju_layer_skin_corner, E1_tens_layer_strength_skin_corner, ...
    E2_tens_layer_strength_skin_corner, E1_compr_layer_strength_skin_corner, E2_compr_layer_strength_skin_corner, ...
    G12_layer_strength_skin_corner, Q_lam_skin_corner, max_sigma_skin_corner_l, shear_skin_corner_l);

%% von Mises stress
v_stress_skin_up = vonMises([max_sigma_skin_up; 0; shear_skin_up]);
v_stress_skin_low = vonMises([max_sigma_skin_low; 0; shear_skin_low]);
v_stress_skin_side = vonMises([max_sigma_skin_side; 0; shear_skin_side]);
v_stress_skin_corner_u = vonMises([max_sigma_skin_corner_u; 0; shear_skin_corner_u]);
v_stress_skin_corner_l = vonMises([max_sigma_skin_corner_l; 0; shear_skin_corner_l]);
