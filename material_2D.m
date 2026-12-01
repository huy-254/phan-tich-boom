% =========================================================================
%  VAT LIEU COMPOSITE CHO BOOM (thay cho CDB400.m, CUD300.m); loi xop: PVC_Foam.m
%    woven   : vai carbon T700S 400 g/m2, mo hinh hoa bang 2 lop +-45 do,
%              moi lop 200 g/m2 (truoc day: CDB400)
%    UD      : carbon T700S mot huong 300 g/m2 (truoc day: CU300 / CUD300)
%  Ten bien: <dac trung>_woven, <dac trung>_UD (loi: <dac trung>_core), de dung
%  voi strrep(stack, 'par', ...) trong cross_section_analysis_boom.m
%  (vd. par_woven -> E1_woven, t_woven, rho_woven, ...).
% =========================================================================

%% Nen epoxy (F201-10), dung chung
Em = 2.9e9;
nju12_m = 0.35;             % From Epoxy 3501-6
G12m = Em/2/(1+nju12_m);
sLm_tens = 155e6;
sLm_compr = 200e6;          % From Epoxy 3501-6
sLTm = 175e6;               % Adjusted to fit data
rho_m = 1200;               % From LY 564 / Aradur 560
phi = 2*pi/180;             % initial fiber misalignment

%% Soi carbon T700S (Table A.2), dung chung
E1f_carb = 230e9;
E2f_carb = 15e9;            % from AS-4
G12f_carb = 27e9;           % from AS-4
nju12f_carb = 0.2;          % from AS-4
sLf_tens_carb = 4.9e9;

%% 1. woven 400 g/m2 (moi lop +-45 = 1/2 tam vai)
rho_f_woven = 1810;
m_f_woven = 0.4;                            % khoi luong soi tren 1 m2 vai
m_m_woven = m_f_woven/.63*.37;              % khoi luong nhua tren 1 m2
vf_woven = m_f_woven/rho_f_woven/(m_f_woven/rho_f_woven + m_m_woven/rho_m);
[E1_woven, E2_woven, G12_woven, nju12_woven, sL_tens_woven, sL_compr_woven, ...
    sT_tens_woven, sT_compr_woven, sLT_woven, rho_woven] = ...
    ply(E1f_carb,E2f_carb,G12f_carb,Em,G12m,vf_woven,sLf_tens_carb,sLm_tens,...
    phi,sLm_compr,sLTm,rho_f_woven,rho_m,nju12f_carb,nju12_m);
t_woven = (m_f_woven/2)/rho_f_woven/vf_woven;  % chieu day 1 lop (nua tam vai)

%% 2. UD 300 g/m2
rho_f_UD = 1800;
m_f_UD = 0.3;
m_m_UD = m_f_UD/.67*.33;
vf_UD = m_f_UD/rho_f_UD/(m_f_UD/rho_f_UD + m_m_UD/rho_m);
[E1_UD, E2_UD, G12_UD, nju12_UD, sL_tens_UD, sL_compr_UD, ...
    sT_tens_UD, sT_compr_UD, sLT_UD, rho_UD] = ...
    ply(E1f_carb,E2f_carb,G12f_carb,Em,G12m,vf_UD,sLf_tens_carb,sLm_tens,...
    phi,sLm_compr,sLTm,rho_f_UD,rho_m,nju12f_carb,nju12_m);
t_UD = m_f_UD/rho_f_UD/vf_UD;                  % chieu day 1 lop
