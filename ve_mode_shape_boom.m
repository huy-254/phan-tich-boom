function ve_mode_shape_boom(interp_sections, mode_vec, y_ref, z_ref, z_S, tieu_de, ten_file)
% Ve be mat boom bien dang theo dang dao dong (hoac chuyen vi tinh), kieu
% Total Deformation cua ANSYS, dong bo voi canh chinh va duoi ngang.
%   interp_sections: [n, 16, 3] nua mat cat (m)
%   mode_vec : [5n,1] [v; dv/dx; w; dw/dx; theta_x] moi nut (v, w: chuyen vi
%              tam cat; vec-to rieng chuan hoa theo khoi luong, hoac chuyen vi tinh)
%   y_ref, z_ref: truc dam (Yc, z_E) - truc trung hoa khi uon
%   z_S      : [n,1] tam cat (truc xoan), nam tren mat Y = Yc
%   tieu_de  : cell 2 dong, vd {'Mode shape so 1, tan so 31.790 Hz', '(uon mat phang dung - phuong Z)'}
%   ten_file : (tuy chon) ten file PNG de xuat, 150 dpi
% Mau: |u| = do lon chuyen vi toan phan (gom ca goc xoay mat cat), tinh voi
% bien do that cua mode_vec; hinh ve phong dai sao cho chuyen vi ngang lon
% nhat cua mat ngoai = 0.05*chieu dai boom (goc xoan phong dai <= 20 do).
cmap_contour = [0 0 1; 0 .7 1; 0 1 1; 0 1 .7; 0 1 0; .7 1 0; 1 1 0; 1 .7 0; 1 0 0];

n = size(interp_sections,1);
v = mode_vec(1:5:end); th = mode_vec(2:5:end);
w = mode_vec(3:5:end); ph = mode_vec(4:5:end); tx = mode_vec(5:5:end);
X0 = zeros(n,31); Y0 = X0; Z0 = X0; UX = X0; UY = X0; UZ = X0;
for k = 1:n
    [X0(k,:), Y0(k,:), Z0(k,:)] = vong_kin(squeeze(interp_sections(k,:,:)));
    % mat cat phang, khong meo: uon quanh truc trung hoa, xoan quanh tam cat
    UX(k,:) = -th(k)*(Y0(k,:) - y_ref) - ph(k)*(Z0(k,:) - z_ref(k));
    UY(k,:) = v(k) - tx(k)*(Z0(k,:) - z_S(k));
    UZ(k,:) = w(k) + tx(k)*(Y0(k,:) - y_ref);
end
U = sqrt(UX.^2 + UY.^2 + UZ.^2);

L = max(X0(:)) - min(X0(:));
sc = 0.05*L/max(max(hypot(UY(:), UZ(:))), eps);
if max(abs(tx)) > 0
    sc = min(sc, (20*pi/180)/max(abs(tx)));
end
X = X0 + sc*UX; Y = Y0 + sc*UY; Z = Z0 + sc*UZ;

figure('Color','w','Position',[100 100 1100 800]); hold on
surf(X, Y, Z, U, 'FaceColor', 'interp', 'EdgeColor', 'none');
% hinh dang chua bien dang (net dut): 4 canh doc boom tai mep thanh ben
for j = [8 9 23 24]
    plot3(X0(:,j), Y0(:,j), Z0(:,j), '--', 'Color', [.6 .6 .6], 'LineWidth', 1);
end
colormap(cmap_contour);
umin = min(U(:)); umax = max(U(:));
clim([umin umax]);
cb = colorbar;
vach = linspace(umin, umax, 10);
nhan = arrayfun(@(t) sprintf('%.3g', t), vach, 'UniformOutput', false);
nhan{1} = [nhan{1} ' Min']; nhan{end} = [nhan{end} ' Max'];
cb.Ticks = vach; cb.TickLabels = nhan;
cb.Label.String = '|u| (m)';
axis equal tight; axis off; view(-55, 30);
title(tieu_de, 'FontSize', 18);
if nargin >= 7 && ~isempty(ten_file)
    exportgraphics(gcf, ten_file, 'Resolution', 150);
end
end

function [x, y, z] = vong_kin(P)
% P: 16x3 nua mat cat -> 31 diem vong kin (1..16, doi xung 15..2, ve lai 1)
Pm = P(15:-1:2,:);
Pm(:,1) = 2*P(16,1) - Pm(:,1);
Pm(:,2) = 2*P(16,2) - Pm(:,2);
R = [P; Pm; P(1,:)];
x = R(:,1)'; y = R(:,2)'; z = R(:,3)';
end
