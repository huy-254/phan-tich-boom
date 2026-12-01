% Dam uon 2 phuong + xoan (5 bac tu do moi nut: v, dv/dx, w, dw/dx, theta_x)
% v, w la chuyen vi cua tam cat S (z = z_S); uon Y va xoan ghep qua quan tinh
% (trong tam khoi luong lech e = z_c - z_S so voi tam cat).
elementLength = x_coord(2:end) - x_coord(1:end-1);
numberElements = n-1;
ndof = 5;
GDof = ndof*(numberElements+1);
avg = @(a) (a(2:end) + a(1:end-1))/2;
EIy = avg(EIy_boom);
EIz = avg(EIz_boom);
m = avg(m_boom);
GJ = avg(GJ_boom);
Ip = avg(Ip_boom);
me = avg(m_boom.*e_boom(:));
Jv = avg(Jv_boom);   % quan tinh quay vo khi uon phuong Y
Jw = avg(Jw_boom);   % quan tinh quay vo khi uon phuong Z

% chi so bac tu do cua nut i
iv = @(i) ndof*(i-1) + 1;  ivp = @(i) ndof*(i-1) + 2;
iw = @(i) ndof*(i-1) + 3;  iwp = @(i) ndof*(i-1) + 4;
it = @(i) ndof*(i-1) + 5;

% BernoulliBeam(..., EI_y, EI_z, ...): EI_y dung cho bac tu do phuong Y (v)
% -> uon phuong Y can EIz_boom; phuong Z (w) can EIy_boom.
[stiffness, mass] = BernoulliBeam(GDof, numberElements, elementLength, EIz, EIy, m, GJ, Ip, me, Jv, Jw);

% rib: khoi luong tap trung (2 phuong tinh tien), quan tinh quay khi uon
% (bac tu do dv/dx, dw/dx), quan tinh xoan va ghep v-theta
for i = find(m_rib_node(:)' > 0)
    mass(iv(i), iv(i)) = mass(iv(i), iv(i)) + m_rib_node(i);
    mass(iw(i), iw(i)) = mass(iw(i), iw(i)) + m_rib_node(i);
    mass(ivp(i), ivp(i)) = mass(ivp(i), ivp(i)) + Jv_rib_node(i);
    mass(iwp(i), iwp(i)) = mass(iwp(i), iwp(i)) + Jw_rib_node(i);
    mass(it(i), it(i)) = mass(it(i), it(i)) + Ip_rib_node(i);
    mass(iv(i), it(i)) = mass(iv(i), it(i)) - em_rib_node(i);
    mass(it(i), iv(i)) = mass(it(i), iv(i)) - em_rib_node(i);
end

% Boundary conditions: ngam hoan toan tai 2 nut idx_fixed (ca xoan)
modeNumber_f = 10;
prescribedDof = reshape(ndof*(idx_fixed(:)' - 1) + (1:ndof)', [], 1);
activeDof = setdiff((1:GDof)', prescribedDof);
[V,Df] = eig(stiffness(activeDof,activeDof), mass(activeDof,activeDof));
Df = diag(sqrt(Df));
[Df,ii] = sort(Df);
Df = Df/2/pi;
Vf = zeros(GDof,modeNumber_f);
Vf(activeDof,1:modeNumber_f) = V(:,ii(1:modeNumber_f));

% phan loai mode theo dong nang: phuong Y (v, dv/dx), Z (w, dw/dx), xoan (theta)
dof_y = sort([iv(1:n) ivp(1:n)])'; dof_z = sort([iw(1:n) iwp(1:n)])'; dof_t = it(1:n)';
mode_kind = cell(modeNumber_f,1);
E_frac = zeros(modeNumber_f,3);
for k = 1:modeNumber_f
    phi = Vf(:,k);
    Ey = phi(dof_y)'*mass(dof_y,dof_y)*phi(dof_y);
    Ez = phi(dof_z)'*mass(dof_z,dof_z)*phi(dof_z);
    Et = phi(dof_t)'*mass(dof_t,dof_t)*phi(dof_t);
    E_frac(k,:) = [Ey Ez Et]/(Ey + Ez + Et);
    [~, j] = max(E_frac(k,:));
    kinds = 'YZX';               % X = xoan
    mode_kind{k} = kinds(j);
end

% Giai rieng: Y + xoan (ghep) va Z
dof_yt = setdiff(sort([dof_y; dof_t]), prescribedDof);
activeDof_z = setdiff(dof_z, prescribedDof);
[V_yt, Df_yt] = eig(stiffness(dof_yt, dof_yt), mass(dof_yt, dof_yt));
[V_z, Df_z] = eig(stiffness(activeDof_z, activeDof_z), mass(activeDof_z, activeDof_z));
[Df_yt, iyt] = sort(sqrt(diag(Df_yt))/2/pi);
[Df_z, iz] = sort(sqrt(diag(Df_z))/2/pi);
nm = modeNumber_f/2;
Vf_yt = zeros(GDof, nm);
Vf_yt(dof_yt,1:nm) = V_yt(:,iyt(1:nm));
Vf_z = zeros(GDof, nm);
Vf_z(activeDof_z,1:nm) = V_z(:,iz(1:nm));

fprintf('GJ: %.1f..%.1f kN.m^2, z_S - z_c tai ngam sau / dau duoi: %.1f / %.1f mm\n', ...
    1e-3*min(GJ_boom), 1e-3*max(GJ_boom), -1e3*e_boom(idx_fixed(end)), -1e3*e_boom(n));
fprintf('Tan so rieng (Hz) va dang (Y: uon ngang, Z: uon dung, X: xoan):\n');
for k = 1:modeNumber_f
    fprintf('  mode %2d: %8.2f Hz  %s  (Y %.2f, Z %.2f, xoan %.2f)\n', k, Df(k), mode_kind{k}, E_frac(k,:));
end

% Force vector: luc Fy tai nut cuoi (dat tai z_load) + moment neu diem dat luc
% nam sau nut cuoi + momen xoan do luc lech so voi tam cat
force_mat = zeros(GDof,1);
force_mat(iv(n)) = Fy_ext;
force_mat(ivp(n)) = Fy_ext*(x_load - x_coord(n));
force_mat(it(n)) = -Fy_ext*(z_load - z_S(n));

% Solve for displacements
deflection = zeros(GDof,1);
deflection(activeDof) = stiffness(activeDof,activeDof)\force_mat(activeDof);
v_load = deflection(iv(n)) - deflection(it(n))*(z_load - z_S(n));
fprintf('Chuyen vi phuong Y tai dau duoi (tam cat / diem dat luc): %.2f / %.2f mm, goc xoan %.4f deg\n', ...
    deflection(iv(n))*1e3, v_load*1e3, deflection(it(n))*180/pi);
