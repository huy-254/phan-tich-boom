close all
clear
clc
% =========================================================================
%  TINH TOAN BOOM PHAI (hinh dang moi, trich tu cum_boom_phai.igs)
%  Phuong phap giu theo project boom cu: mat cat thanh mong 16 diem (nua
%  mat cat), CLT cho tung vung xep lop, dam Euler-Bernoulli uon 2 phuong + xoan
%  St-Venant (5 bac tu do/nut: v, dv/dx, w, dw/dx, theta_x; GJ theo Bredt-Batho),
%  Tsai-Hill cho tung lop.
%
%  HE TOA DO:
%     X: doc boom, huong ve phia duoi (mui boom x = -0.355 m, duoi x = 3.2999 m)
%     Y: sang phai (phuong sai canh), mat doi xung cua boom Y = Yc = 1.560 m
%     Z: huong len (code cu: Z huong xuong)
%  Nua mat cat duoc mo hinh hoa la nua phia trong (Y < Yc), doi xung qua Y = Yc.
%
%  Thu tu 16 diem cua nua mat cat (giong code cu):
%
%        1-----2                Z
%               \  goc tren      ^
%                8 (3..7)        |
%                 \              +----> -Y (ra phia ngoai nua mat cat)
%                  \  thanh ben 8-9
%                   9
%                  /  goc duoi (10..14)
%       16-------15
%
%     ele 1: nua canh tren | ele 2-7: goc tren | ele 8: thanh ben
%     ele 9-14: goc duoi   | ele 15: nua canh duoi
%  Vung canh xuyen qua boom (-0.6 < x < 628.8 mm) da duoc dong kin: vo tren
%  va thanh ben lay tu mat CAD chua cat, goc bo tren dung lai voi R ~ 22 mm.
% =========================================================================

% vat lieu: composite (woven, UD) va loi xop PVC
material_2D
PVC_Foam

% tham so ve do thi
font_size = 14;
line_width = 1.5;

%% ===================== THAM SO CAN XAC NHAN =============================
% (gia tri mac dinh, xem ghi chu; doi o day, khong can sua cac file khac)
Yc = 1.560;                 % [m] mat doi xung cua boom
x_fixed = [0.160; 0.578];   % [m] 2 diem ngam: vach tai 2 dam canh (trong file IGES)
Fy_ext = 3197.8;            % [N] luc ngang (phuong Y) tai duoi boom - lay theo boom cu
x_load = [];                % [m] diem dat luc; [] = dau duoi boom
% vung xep lop (do tren CATIA boom moi):
%   KV1: doan dau boom (noi voi canh chinh), x <= x_KV1
%   KV2: doan giua,  x_KV1 < x <= x_KV3
%   KV3: doan cuoi,  x >  x_KV3
x_KV1 = 1.200;              % [m] ranh gioi KV1/KV2
x_KV3 = 2.430;              % [m] ranh gioi KV2/KV3
x_ribC = 1.041196;          % rib dung loi F20 (rib C); cac rib khac F10
% mat giua lop vo so voi be mat CAD: be mat IGES la MAT NGOAI cua vo
% -> mat giua lech vao trong t/2 (-1). (+1: lech ra ngoai nhu code cu, 0: trung)
offset_skin = -1;
% goc bo tron (diem 2-8 va 9-15) luon tinh nhu quat vanh khan xep lop (corner_annulus.m):
% R_ngoai = R (khop tu be mat IGES), R_trong = R - t, tich phan chinh xac tung lop
% (thu tu tu ngoai vao trong) - vi goc co ban kinh nho ma xep lop lai day.

%% toa do cac mat cat mau
n_point_per_section = 16;
n = 100; % tong so mat cat (nut dam)

load toa_do_cac_mat_cat.txt   % [mm] moi mat cat 16 dong: x y z
n_sample_section = size(toa_do_cac_mat_cat,1)/n_point_per_section;
sample_sections = reshape(toa_do_cac_mat_cat*1e-3, [n_point_per_section, n_sample_section, 3]);
sample_sections = permute(sample_sections, [2 1 3]);   % [n_sample, 16, 3]
x_sample = sample_sections(:,1,1);

%% toa do cac rib (gom ca 2 vach dam canh tai diem ngam)
load x_rib_boom.txt
x_rib_boom = x_rib_boom(:)*1e-3;
n_rib = length(x_rib_boom);
rib_fixed = false(n_rib,1);
for k = 1:numel(x_fixed)
    rib_fixed(abs(x_rib_boom - x_fixed(k)) < 1e-4) = true;
end

%% vi tri cac nut dam: chia deu, roi keo nut gan nhat ve diem ngam va rib
x_coord = linspace(x_sample(1), x_sample(end), n)';
x_key = unique([x_fixed; x_rib_boom; x_KV1; x_KV3]);   % co nut dung tai ranh gioi KV
for k = 1:numel(x_key)
    [~, i] = min(abs(x_coord - x_key(k)));
    x_coord(i) = x_key(k);
end
x_coord = sort(x_coord);
if numel(unique(x_coord)) < n
    error('Hai nut trung nhau - tang n hoac kiem tra lai x_key.');
end

idx_fixed = zeros(numel(x_fixed),1);
for k = 1:numel(x_fixed)
    idx_fixed(k) = find(abs(x_coord - x_fixed(k)) < 1e-9);
end
idx_rib = zeros(n_rib,1);
for k = 1:n_rib
    idx_rib(k) = find(abs(x_coord - x_rib_boom(k)) < 1e-9);
end

%% noi suy toa do cac mat cat theo x
interp_sections = zeros(n, n_point_per_section, 3);
for i = 1:n_point_per_section
    interp_sections(:,i,1) = x_coord;
    interp_sections(:,i,2) = interp1(x_sample, sample_sections(:,i,2), x_coord, 'linear');
    interp_sections(:,i,3) = interp1(x_sample, sample_sections(:,i,3), x_coord, 'linear');
end

% ban dau chua co bien dang
% bac tu do moi nut: [v, dv/dx, w, dw/dx, theta_x] (v, w: chuyen vi cua tam cat)
ndof = 5;
GDof = ndof*n;
deflection = zeros(GDof,1);

%% Luc cat F_shear va moment uon M_b (goi tua don tai 2 diem ngam, nhu code cu)
if isempty(x_load), x_load = x_coord(end); end
x1 = x_fixed(1); x2 = x_fixed(2);
Fy_fixed_2 = -Fy_ext*(x_load - x1)/(x2 - x1);   % phan luc tai x2
Fy_fixed_1 = -Fy_ext - Fy_fixed_2;              % phan luc tai x1
Fy_shear = zeros(n,1);
M_b = zeros(n,1);
for ii = 1:n
    if x_coord(ii) >= x2
        Fy_shear(ii) = Fy_ext;
        M_b(ii) = Fy_ext*(x_load - x_coord(ii));
    elseif x_coord(ii) >= x1
        Fy_shear(ii) = Fy_ext + Fy_fixed_2;
        M_b(ii) = Fy_ext*(x_load - x_coord(ii)) + Fy_fixed_2*(x2 - x_coord(ii));
    end
end

% Diem dat ngoai luc: trong tam chu vi mat cat dau duoi (rib cuoi)
y_coord = interp_sections(n,:,2);
z_coord = interp_sections(n,:,3);
ele_length = sqrt(diff(y_coord).^2 + diff(z_coord).^2);
zmid = 0.5*(z_coord(1:end-1)+z_coord(2:end));
z_load = sum(ele_length.*zmid)/sum(ele_length);

% khoi tao cac bien
f_skin_up = zeros(n, 50);
f_skin_low = zeros(n, 50);
f_skin_side = zeros(n, 50);
f_skin_corner_u = zeros(n, 100);
f_skin_corner_l = zeros(n, 100);

%% phan tich mat cat
m_boom = zeros(n,1);        % [kg/m] khoi luong tren don vi dai (vo)
m_rib_node = zeros(n,1);    % [kg] khoi luong rib tap trung tai nut
EIy_boom = zeros(n,1);      % [N.m^2] uon trong mat phang dung (phuong Z)
EIz_boom = zeros(n,1);      % [N.m^2] uon trong mat phang ngang (phuong Y)
EA_boom = zeros(n,1);
z_E = zeros(n,1);
R_corner = zeros(n,2);      % [m] ban kinh ngoai goc tren/duoi (khop tu IGES)
r_in_corner = zeros(n,2);   % [m] ban kinh trong = max(R - t, 0)
lost_corner = zeros(n,2);   % ty le vat lieu goc bi cat do t > R
% xoan
z_S = zeros(n,1);           % [m] tam cat (tren mat doi xung Y = Yc)
GJ_boom = zeros(n,1);       % [N.m^2] do cung xoan (Bredt-Batho)
Ip_boom = zeros(n,1);       % [kg.m] momen quan tinh khoi luong vo quanh truc qua tam cat
e_boom = zeros(n,1);        % [m] z trong tam khoi luong - z_S
Jv_boom = zeros(n,1);       % [kg.m] quan tinh quay vo khi uon phuong Y: int rho (y-Yc)^2 dA
Jw_boom = zeros(n,1);       % [kg.m] quan tinh quay vo khi uon phuong Z: int rho (z-z_E)^2 dA
z_c = zeros(1,n); x_c = zeros(1,n); y_c = zeros(1,n);
mA_rib_node = zeros(n,1);   % [kg/m^2] khoi luong rib tren 1 m^2
Ip_rib_node = zeros(n,1);   % [kg.m^2] momen quan tinh rib quanh tam cat
em_rib_node = zeros(n,1);   % [kg.m] m_rib*(z trong tam rib - z_S)
Jv_rib_node = zeros(n,1);   % [kg.m^2] quan tinh quay rib khi uon phuong Y: int (y-Yc)^2 dm
Jw_rib_node = zeros(n,1);   % [kg.m^2] quan tinh quay rib khi uon phuong Z: int (z-z_E)^2 dm

for ii = 1:n
    y_coord = interp_sections(ii,:,2);
    z_coord = interp_sections(ii,:,3);
    cross_section_analysis_boom
end
fprintf('z_load = %.4f m, z_E tai dau duoi = %.4f m\n', z_load, z_E(n));
fprintf('Goc bo tron: R = %.1f..%.1f mm, R_trong nho nhat = %.2f mm, vat lieu bi cat toi da %.1f%%\n', ...
    1e3*min(R_corner(:)), 1e3*max(R_corner(:)), 1e3*min(r_in_corner(:)), 100*max(lost_corner(:)));
fprintf('Khoi luong vo = %.3f kg, rib = %.3f kg\n', ...
    trapz(x_coord, m_boom), sum(m_rib_node));

%% xuat thong so dam tuong duong ra file txt (don vi SI)
%  E: trong tam theo modun dan hoi (truc trung hoa), S: tam xoan (tam cat),
%  C: trong tam khoi luong (vo + rib)
%  m, Im, z_C gom ca rib: khoi luong tap trung cua rib tai nut i duoc rai
%  deu tren chieu dai anh huong L_i cua nut (nua khoang toi 2 nut ke ben),
%  dung bang trong so cua trapz -> trapz(x, m) = m_vo + tong m_rib.
%  Im: momen quan tinh khoi luong tren 1 m dai quanh truc qua tam xoan S
%  Jv, Jw: quan tinh quay khi uon tren 1 m dai (vo + rib), quanh truc trung hoa:
%      Jv = int rho (y - y_E)^2 dA (uon phuong Y), Jw = int rho (z - z_E)^2 dA (uon phuong Z)
%  e = z_C - z_S (lech trong tam khoi luong so voi tam xoan)
L_trib = zeros(n,1);
L_trib(1:end-1) = L_trib(1:end-1) + diff(x_coord)/2;
L_trib(2:end)   = L_trib(2:end)   + diff(x_coord)/2;
m_eq  = m_boom + m_rib_node./L_trib;                          % [kg/m]
Im_eq = Ip_boom + Ip_rib_node./L_trib;                        % [kg.m]
Jv_eq = Jv_boom + Jv_rib_node./L_trib;                        % [kg.m] quan tinh quay uon Y, quanh y = Yc
Jw_eq = Jw_boom + Jw_rib_node./L_trib;                        % [kg.m] quan tinh quay uon Z, quanh z = z_E
me_eq = m_boom.*e_boom + em_rib_node./L_trib;                 % [kg] = m*(z_C - z_S)
e_eq  = me_eq./m_eq;                                          % [m]
z_C_eq = z_S + e_eq;                                          % [m]
y_C_eq = y_c(:);                                              % vo va rib doi xung qua Y = Yc
fprintf('Khoi luong dam tuong duong (trapz) = %.3f kg\n', trapz(x_coord, m_eq));

ten_cot = {'x','EIy','EIz','GJ','EA','m','Im','Jv','Jw','e','y_E','z_E','y_S','z_S','y_C','z_C'};
don_vi  = {'(m)','(N.m^2)','(N.m^2)','(N.m^2)','(N)','(kg/m)','(kg.m)','(kg.m)','(kg.m)','(m)', ...
           '(m)','(m)','(m)','(m)','(m)','(m)'};
du_lieu = [x_coord, EIy_boom, EIz_boom, GJ_boom, EA_boom, m_eq, Im_eq, Jv_eq, Jw_eq, e_eq, ...
           Yc*ones(n,1), z_E(:), Yc*ones(n,1), z_S(:), y_C_eq, z_C_eq];
nc = numel(ten_cot);
fid = fopen('equivalent_beam_for_boom.txt', 'w');
fprintf(fid, [repmat('%14s ', 1, nc-1) '%14s\n'], ten_cot{:});
fprintf(fid, [repmat('%14s ', 1, nc-1) '%14s\n'], don_vi{:});
fprintf(fid, [repmat('%14.6e ', 1, nc-1) '%14.6e\n'], du_lieu');
fclose(fid);
fprintf('Da ghi thong so dam tuong duong ra equivalent_beam_for_boom.txt (%d tram)\n', n);

% ve minh hoa be mat boom
ve_be_mat_boom(interp_sections, deflection)

%% deflection and natural frequency of boom
coupled_beam_boom

% ve boom bien dang (kieu Total Deformation)
ve_mode_shape_boom(interp_sections, deflection, Yc, z_E, z_S, ...
    {sprintf('Chuyen vi tinh, Fy = %.1f N', Fy_ext), ...
     sprintf('(chuyen vi dau duoi = %.2f mm)', v_load*1e3)}, 'boom_chuyen_vi_tinh.png');

%% tinh chat mat cat doc boom
figure
subplot(3,1,1); plot(x_coord, EIz_boom, 'LineWidth', line_width); hold on
plot(x_coord, EIy_boom, 'LineWidth', line_width); plot(x_coord, GJ_boom, 'LineWidth', line_width); grid on
legend('EI_z (uon phuong Y)', 'EI_y (uon phuong Z)', 'GJ (xoan)'); ylabel('EI, GJ (N.m^2)')
subplot(3,1,2); plot(x_coord, m_boom, 'LineWidth', line_width); grid on; ylabel('m (kg/m)')
subplot(3,1,3); plot(x_coord, M_b, 'LineWidth', line_width); grid on; ylabel('M_b (N.m)'); xlabel('x (m)')

%% mode shapes: ve be mat boom bien dang (6 mode dau cua bai toan ghep)
ten_loai = struct('Y', '(uon mat phang ngang - phuong Y)', 'Z', '(uon mat phang dung - phuong Z)', ...
    'X', '(xoan quanh truc boom)');
for k = 1:6
    loai = ten_loai.(mode_kind{k});
    ve_mode_shape_boom(interp_sections, Vf(:,k), Yc, z_E, z_S, ...
        {sprintf('Mode shape so %d, tan so %.3f Hz', k, Df(k)), loai}, sprintf('boom_mode_%d.png', k));
end

figure
for i = 1:modeNumber_f/2
    subplot(modeNumber_f/2,1,i)
    yyaxis left; plot(x_coord, Vf_yt(1:ndof:end,i)*1e3, 'LineWidth', line_width); ylabel('v (mm)')
    yyaxis right; plot(x_coord, Vf_yt(5:ndof:end,i), 'LineWidth', line_width); ylabel('	heta_x (rad)')
    xlabel('x (m)')
    grid on
    title(['Mode uốn ngang (Y) + xoắn ', num2str(i), ', f = ', num2str(Df_yt(i), '%.2f'), ' Hz'])
end

figure
for i = 1:modeNumber_f/2
    subplot(modeNumber_f/2,1,i)
    plot(x_coord, Vf_z(3:ndof:end,i)*1e3, 'LineWidth', line_width)
    xlabel('x (m)')
    ylabel(['Chuyển vị ', num2str(i), ' (mm)'])
    grid on
    title(['Mode uốn trong mặt phẳng đứng (phương Z) ', num2str(i), ', f = ', num2str(Df_z(i), '%.2f'), ' Hz'])
end

%% Nghich dao HSAT along the boom
ten_file = {'IRF_UP.txt','IRF_LOW.txt','IRF_SIDE.txt','IRF_CORNER_U.txt','IRF_CORNER_L.txt'};
f_beam = {f_skin_up, f_skin_low, f_skin_side, f_skin_corner_u, f_skin_corner_l};
tieu_de = {'Vỏ trên boom','Vỏ dưới boom','Vỏ bên boom','Góc trên boom','Góc dưới boom'};
vi_tri = [1 3 5 2 4];
figure
for k = 1:numel(f_beam)
    subplot(3,2,vi_tri(k));
    plot(x_coord, max(f_beam{k}, [], 2), 'b-', 'LineWidth', line_width, 'DisplayName', 'Mô hình dầm');
    hold on;
    if exist(ten_file{k}, 'file')
        IRF = load(ten_file{k});
        plot(IRF(:,1)/1e3, IRF(:,2), 'r-', 'LineWidth', line_width, 'DisplayName', 'ANSYS')
    end
    xlabel('x(m)');
    ylabel('Nghịch đảo HSAT');
    title(tieu_de{k});
    legend('show');
    grid on;
    set(gca, 'FontSize', font_size);
end
