function ve_be_mat_boom(sections_coord, deflection)
    % Ve nua mat cat (diem 1..16) va nua doi xung qua diem 16 (giua canh duoi)
    figure; hold on; grid on; axis equal;
    n = size(sections_coord,1);
    for k = 1:n
        pts = squeeze(sections_coord(k,:,:));
        plot3(pts(:,1), pts(:,2), pts(:,3), 'color', 'b');
        plot3(2*pts(16,1) - pts(:,1), 2*pts(16,2) - pts(:,2), pts(:,3), 'color', 'b');
    end
    xlabel('X'); ylabel('Y'); zlabel('Z');
    if any(deflection)
        title('Boom biến dạng');
    else
        title('Interpolated boom cross-sections');
    end
    view(3)
end
