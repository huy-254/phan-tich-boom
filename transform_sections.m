function deformed_sections = transform_sections(interp_sections, deflection, y_ref, z_ref)
    % interp_sections: [n_section, n_point, 3]
    % deflection: [4*n_section, 1], chứa [dy1; theta1; dz1; phi1; dy2; theta2; dz2; phi2; ...]
    %   theta = dv/dx (uon phuong Y), phi = dw/dx (uon phuong Z)
    % y_ref: Y cua truc dam (Yc); z_ref: [n_section,1] Z cua truc dam (z_E)
    % Mat cat quay quanh diem tren truc dam (x_i, y_ref, z_ref(i)), sau do tinh tien.
    n_section = size(interp_sections,1);

    deformed_sections = zeros(size(interp_sections));
    for ii = 1:n_section
        pts = squeeze(interp_sections(ii,:,:)); % [n_point, 3]
        dy = deflection(4*ii-3);      % translate along y
        theta = deflection(4*ii-2);   % rotate about z (rad)
        dz = deflection(4*ii-1);      % translate along z
        phi = deflection(4*ii);       % slope dw/dx -> quay quanh y mot goc -phi

        % Rotation about z-axis
        Rz = [cos(theta), -sin(theta), 0;
              sin(theta),  cos(theta), 0;
              0,           0,          1];
        % Rotation about y-axis (goc -phi de mat cat vuong goc voi truc bien dang)
        Ry = [cos(-phi), 0, sin(-phi);
              0,         1, 0;
             -sin(-phi), 0, cos(-phi)];

        ref = [pts(1,1), y_ref, z_ref(ii)];
        pts_new = (Ry * (Rz * (pts - ref)') )' + ref; % rotate

        % Apply translation
        pts_new(:,2) = pts_new(:,2) + dy; % translate y
        pts_new(:,3) = pts_new(:,3) + dz; % translate z
        deformed_sections(ii,:,:) = pts_new;
    end
end
