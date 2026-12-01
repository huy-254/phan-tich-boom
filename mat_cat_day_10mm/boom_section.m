function [yz, info] = boom_section(x, frame)
%BOOM_SECTION  Toa do cac diem tren mat cat ngang boom phai tai tram x (mm).
%
%   yz = boom_section(x)            -> toa do LOCAL  [y_l z_l] (N x 2), mm
%   yz = boom_section(x,'global')   -> toa do GLOBAL [Y Z]     (N x 2), mm
%   [yz,info] = boom_section(...)   -> them thong tin (xem duoi)
%
%   Du lieu lay tu boom_sections.mat (cat truc tiep tu CATIA IGES
%   cum_boom_phai.igs, mat phang cat X = const, cach nhau 10 mm).
%   Giua hai tram du lieu: noi suy tuyen tinh tung diem (cac mat cat co cung
%   so diem va cung cach chia doan nen noi suy theo chi so la hop le).
%
%   He toa do local:  y_l = Y - 1560 (mat doi xung cua boom),
%                     z_l = Z - z_mid(x),  z_mid = (z_top + z_bot)/2.
%   Thu tu diem: bat dau o giua canh tren, di nguoc chieu kim dong ho trong
%   mat phang (y,z): canh tren -> goc tren trong (y<0) -> thanh ben trong ->
%   goc duoi -> canh duoi -> goc duoi -> thanh ben ngoai -> goc tren -> ve
%   giua canh tren. Diem dau KHONG lap lai o cuoi (duong cong kin).
%
%   Vung hop le: -355 <= x <= -1   (doan mui, truoc canh truoc canh)
%                 629 <= x <= 3299.9 (doan than boom sau canh)
%   Vung -0.6 < x < 628.8 la vung canh xuyen qua boom (vo bi khoet), khong
%   co mat cat kin -> ham bao loi.
%
%   info.seg_id   : (N x 1) chi so doan 1..9 cua tung diem
%   info.seg_name : ten 9 doan
%   info.z_mid    : z_mid(x) global (mm), info.y_c = 1560
%   info.params   : [b_top b_bot h ...] xem info.param_names

persistent D
if isempty(D)
    D = load(fullfile(fileparts(mfilename('fullpath')), 'boom_sections.mat'));
end
if nargin < 2, frame = 'local'; end

X = D.X(:).';
if x < X(1) - 1e-9 || x > X(end) + 1e-9
    error('boom_section: x = %.2f nam ngoai pham vi du lieu [%.1f, %.1f].', x, X(1), X(end));
end
if x > D.x_cut(1) && x < D.x_cut(2)
    error(['boom_section: x = %.2f nam trong vung canh xuyen qua boom ' ...
           '(%.1f < x < %.1f), mat cat khong kin.'], x, D.x_cut(1), D.x_cut(2));
end

% tim hai tram bao quanh x (khong noi suy qua vung khoet)
if x <= D.x_cut(1), idx = find(X <= D.x_cut(1)); else, idx = find(X >= D.x_cut(2)); end
Xs = X(idx);
k  = find(Xs <= x, 1, 'last');
if isempty(k), k = 1; end
if k == numel(Xs), k = k - 1; end
t  = (x - Xs(k)) / (Xs(k+1) - Xs(k));
t  = min(max(t, 0), 1);
i1 = idx(k); i2 = idx(k+1);

Y = (1-t)*D.Y(:,i1) + t*D.Y(:,i2);
Z = (1-t)*D.Z(:,i1) + t*D.Z(:,i2);
zmid = (1-t)*D.z_mid(i1) + t*D.z_mid(i2);

switch lower(frame)
    case 'global', yz = [Y Z];
    case 'local',  yz = [Y - D.y_c, Z - zmid];
    otherwise, error('frame phai la ''local'' hoac ''global''.');
end

if nargout > 1
    info.x = x;
    info.y_c = D.y_c;
    info.z_mid = zmid;
    info.seg_id = D.seg_id(:);
    info.seg_name = D.seg_name;
    info.params = (1-t)*D.params(i1,:) + t*D.params(i2,:);
    info.param_names = D.param_names;
end
end
