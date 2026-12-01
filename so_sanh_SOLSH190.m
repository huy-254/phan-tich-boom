% So sanh mo hinh dam (main_boom) voi ANSYS SOLSH190 (chay_boom_SOLSH190.bat).
% Chay sau main_boom, dung chung workspace.
n_modes_plot = 7;          % so mode dau tien dua vao ma tran MAC va hinh mode shape
mac_threshold = 0.8;       % MAC >= nguong thi coi la cung mot dang dao dong
save_figures = false;      % true: ghi de hinh_bao_cao/mode_pair_<j>.png

%% 1. Doc ket qua ANSYS
results_text = fileread('boom_SOLSH190_results.txt');
mass_token = regexp(results_text, 'Tong khoi luong boom:\s*([\d.]+)', 'tokens', 'once');
mass_fem = str2double(mass_token{1});
freq_tokens = regexp(results_text, 'f =\s*([\d.]+) Hz', 'tokens');
n_modes_fem = numel(freq_tokens);
freq_fem = zeros(n_modes_fem, 1);
for j = 1:n_modes_fem
    freq_fem(j) = str2double(freq_tokens{j}{1});
end

% chuyen vi tinh: cac dong co cot 1 = 0 trong file curves (cot 2 = x, cot 3 = UY, m)
curve_data = readmatrix('boom_SOLSH190_curves.txt', 'FileType', 'text');
is_static = curve_data(:,1) == 0;
x_static_fem = curve_data(is_static, 2);
uy_static_fem = curve_data(is_static, 3);

% nut mat ngoai: hang = tram doc boom, cot = vi tri tren chu vi mat cat
node_id = readmatrix('boom_SOLSH190_oml_nodes.txt', 'FileType', 'text', 'NumHeaderLines', 1);
node_xyz = readmatrix('boom_SOLSH190_oml_xyz.txt', 'FileType', 'text', 'NumHeaderLines', 1);
node_disp = readmatrix('boom_SOLSH190_shapes.txt', 'FileType', 'text');
n_nodes = size(node_xyz, 1);
[n_stations, n_perimeter] = size(node_id);

x_node = reshape(node_xyz(node_id, 1), n_stations, n_perimeter);
y_node = reshape(node_xyz(node_id, 2), n_stations, n_perimeter);
z_node = reshape(node_xyz(node_id, 3), n_stations, n_perimeter);

% dang dao dong ANSYS tai nut mat ngoai: [n_stations, n_perimeter, n_modes]
ux_fem = zeros(n_stations, n_perimeter, n_modes_fem);
uy_fem = ux_fem;
uz_fem = ux_fem;
for j = 1:n_modes_fem
    rows = (j-1)*n_nodes + node_id;
    ux_fem(:,:,j) = reshape(node_disp(rows, 1), n_stations, n_perimeter);
    uy_fem(:,:,j) = reshape(node_disp(rows, 2), n_stations, n_perimeter);
    uz_fem(:,:,j) = reshape(node_disp(rows, 3), n_stations, n_perimeter);
end

%% 2. Trai dang dao dong cua dam len cac nut mat ngoai (mat cat phang)
% u_x = -v'(y - Yc) - w'(z - z_E),  u_y = v - theta (z - z_S),  u_z = w + theta (y - Yc)
n_modes_beam = size(Vf, 2);
ux_beam = zeros(n_stations, n_perimeter, n_modes_beam);
uy_beam = ux_beam;
uz_beam = ux_beam;
interp_to_nodes = @(beam_values) interp1(x_coord, beam_values, x_node, 'linear', 'extrap');
z_E_node = interp_to_nodes(z_E);
z_S_node = interp_to_nodes(z_S);
for k = 1:n_modes_beam
    v     = interp_to_nodes(Vf(1:ndof:end, k));
    dv_dx = interp_to_nodes(Vf(2:ndof:end, k));
    w     = interp_to_nodes(Vf(3:ndof:end, k));
    dw_dx = interp_to_nodes(Vf(4:ndof:end, k));
    twist = interp_to_nodes(Vf(5:ndof:end, k));
    ux_beam(:,:,k) = -dv_dx.*(y_node - Yc) - dw_dx.*(z_node - z_E_node);
    uy_beam(:,:,k) = v - twist.*(z_node - z_S_node);
    uz_beam(:,:,k) = w + twist.*(y_node - Yc);
end

%% 3. Ma tran MAC (hang: mode dam, cot: mode ANSYS)
MAC = zeros(n_modes_beam, n_modes_fem);
for k = 1:n_modes_beam
    phi_beam = [reshape(ux_beam(:,:,k), [], 1); reshape(uy_beam(:,:,k), [], 1); reshape(uz_beam(:,:,k), [], 1)];
    for j = 1:n_modes_fem
        phi_fem = [reshape(ux_fem(:,:,j), [], 1); reshape(uy_fem(:,:,j), [], 1); reshape(uz_fem(:,:,j), [], 1)];
        MAC(k,j) = (phi_beam'*phi_fem)^2 / ((phi_beam'*phi_beam)*(phi_fem'*phi_fem));
    end
end

% ghep cap: voi moi mode ANSYS, chon mode dam co MAC lon nhat
matched_beam_mode = zeros(n_modes_fem, 1);   % 0 = khong co mode dam tuong ung
matched_mac = zeros(n_modes_fem, 1);
for j = 1:n_modes_fem
    [matched_mac(j), k] = max(MAC(:,j));
    if matched_mac(j) >= mac_threshold
        matched_beam_mode(j) = k;
    end
end

%% 4. In ket qua
mass_beam = trapz(x_coord, m_boom) + sum(m_rib_node);
tip_uy_fem = uy_static_fem(end);
fprintf('\n===== So sanh mo hinh dam - SOLSH190 =====\n');
fprintf('Khoi luong: dam %.3f kg, SOLSH190 %.3f kg (%+.1f%%)\n', ...
    mass_beam, mass_fem, 100*(mass_beam/mass_fem - 1));
fprintf('Chuyen vi Y dau duoi: dam %.2f mm, SOLSH190 %.2f mm (%+.1f%%)\n', ...
    v_load*1e3, tip_uy_fem*1e3, 100*(v_load/tip_uy_fem - 1));
fprintf(' SOLSH190         | mode dam tuong ung\n');
fprintf(' mode   f (Hz)    | mode  loai   f (Hz)     sai khac   MAC\n');
for j = 1:n_modes_fem
    k = matched_beam_mode(j);
    if k > 0
        fprintf(' %3d  %9.2f    | %3d    %s   %9.2f   %+6.1f%%   %.3f\n', j, freq_fem(j), ...
            k, mode_kind{k}, Df(k), 100*(Df(k)/freq_fem(j) - 1), matched_mac(j));
    else
        fprintf(' %3d  %9.2f    |  -  (khong co mode dam tuong ung, MAC max %.2f)\n', ...
            j, freq_fem(j), matched_mac(j));
    end
end

%% 5. Hinh ma tran MAC
n_plot = min([n_modes_plot, n_modes_beam, n_modes_fem]);
figure('Color', 'w');
imagesc(MAC(1:n_plot, 1:n_plot));
axis image; colormap(flipud(gray)); clim([0 1]); colorbar
for k = 1:n_plot
    for j = 1:n_plot
        if MAC(k,j) >= 0.5
            text_color = 'w';
        else
            text_color = 'k';
        end
        text(j, k, sprintf('%.2f', MAC(k,j)), 'HorizontalAlignment', 'center', 'Color', text_color);
    end
end
xlabel('Mode SOLSH190'); ylabel('Mode mô hình dầm'); title('MAC 3D (nút mặt ngoài)')
set(gca, 'XTick', 1:n_plot, 'YTick', 1:n_plot, 'YDir', 'normal', 'FontSize', font_size)

%% 6. Hinh chuyen vi tinh theo phuong Y
uy_static_beam = deflection(1:ndof:end) - deflection(5:ndof:end).*(z_load - z_S);
figure('Color', 'w');
plot(x_static_fem, uy_static_fem*1e3, 'r-', 'LineWidth', line_width, 'DisplayName', 'SOLSH190'); hold on
plot(x_coord, uy_static_beam*1e3, 'b--', 'LineWidth', line_width, 'DisplayName', 'Mô hình dầm');
xlabel('x (m)'); ylabel('Chuyển vị Y (mm)'); legend('show', 'Location', 'northwest');
title('So sánh chuyển vị theo phương Y'); grid on; set(gca, 'FontSize', font_size)

%% 7. Hinh tan so rieng
freq_beam_matched = nan(n_modes_fem, 1);
for j = 1:n_modes_fem
    if matched_beam_mode(j) > 0
        freq_beam_matched(j) = Df(matched_beam_mode(j));
    end
end
figure('Color', 'w');
bar(1:n_modes_fem, [freq_fem freq_beam_matched]);
legend('SOLSH190', 'Mô hình dầm', 'Location', 'northwest')
xlabel('Mode SOLSH190'); ylabel('f (Hz)'); title('So sánh tần số riêng'); grid on
set(gca, 'FontSize', font_size)

%% 8. Hinh mode shape tung cap (trai: dam, phai: SOLSH190)
contour_cmap = [0 0 1; 0 .7 1; 0 1 1; 0 1 .7; 0 1 0; .7 1 0; 1 1 0; 1 .7 0; 1 0 0];
closed_loop = [1:n_perimeter, 1];
boom_length = max(x_node(:)) - min(x_node(:));
for j = 1:n_plot
    k = matched_beam_mode(j);
    if k == 0
        continue
    end
    UX = {ux_beam(:,:,k), ux_fem(:,:,j)};
    UY = {uy_beam(:,:,k), uy_fem(:,:,j)};
    UZ = {uz_beam(:,:,k), uz_fem(:,:,j)};

    % dua mode dam ve cung dau va cung bien do voi mode ANSYS
    dot_beam_fem = sum(UX{1}.*UX{2} + UY{1}.*UY{2} + UZ{1}.*UZ{2}, 'all');
    dot_beam_beam = sum(UX{1}.^2 + UY{1}.^2 + UZ{1}.^2, 'all');
    amplitude_ratio = dot_beam_fem/dot_beam_beam;
    UX{1} = amplitude_ratio*UX{1};  UY{1} = amplitude_ratio*UY{1};  UZ{1} = amplitude_ratio*UZ{1};

    u_magnitude = {sqrt(UX{1}.^2 + UY{1}.^2 + UZ{1}.^2), sqrt(UX{2}.^2 + UY{2}.^2 + UZ{2}.^2)};
    u_max = max([u_magnitude{1}(:); u_magnitude{2}(:)]);
    u_transverse_max = max(sqrt(UY{2}(:).^2 + UZ{2}(:).^2));
    deform_scale = 0.05*boom_length/u_transverse_max;

    panel_titles = {sprintf('Mô hình dầm: mode %d (%s), f = %.2f Hz', k, mode_kind{k}, Df(k)), ...
                    sprintf('SOLSH190: mode %d, f = %.2f Hz', j, freq_fem(j))};
    figure('Color', 'w', 'Position', [50 100 1600 650]);
    for panel = 1:2
        subplot(1, 2, panel); hold on
        X = x_node + deform_scale*UX{panel};
        Y = y_node + deform_scale*UY{panel};
        Z = z_node + deform_scale*UZ{panel};
        surf(X(:,closed_loop), Y(:,closed_loop), Z(:,closed_loop), u_magnitude{panel}(:,closed_loop), ...
            'FaceColor', 'interp', 'EdgeColor', 'none');
        colormap(gca, contour_cmap); clim([0 u_max]);
        axis equal tight off; view(-55, 30); camlight headlight; lighting gouraud
        title(panel_titles{panel}, 'FontSize', 13);
    end
    cb = colorbar('Position', [0.93 0.2 0.015 0.6]);
    cb.Label.String = '|u| (chuẩn hóa)';
    sgtitle(sprintf('Cặp mode %d - MAC = %.3f, sai khác tần số %+.1f%%', ...
        j, matched_mac(j), 100*(Df(k)/freq_fem(j) - 1)), 'FontSize', 15, 'FontWeight', 'bold');
    if save_figures
        exportgraphics(gcf, fullfile('hinh_bao_cao', sprintf('mode_pair_%d.png', j)), 'Resolution', 150); %#ok<UNRCH>
    end
end
