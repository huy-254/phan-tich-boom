# -*- coding: utf-8 -*-
"""
gen_apdl_for_boom_SOLSH190.py - Sinh file APDL mo hinh KHOI nhieu lop cho boom phai.

Cung cach lam voi gen_apdl_for_wing_SOLSH190.py (canh chinh), du lieu lay tu
main_boom.m / cross_section_analysis_boom.m / toa_do_cac_mat_cat.txt:
  B1. Doc 17 mat cat mau (nua mat cat 16 diem, mm) va noi suy theo x nhu main_boom.m.
      Dung lai duong bao ngoai (OML) kin cua ca mat cat: 4 doan thang + 4 goc bo
      (cung tron fit qua 7 diem cua moi goc).
  B2. Tai moi diem, offset vao trong theo chieu day cac "tang" xep lop:
        tang 1 = woven ngoai, tang 2 = loi (chia N_T2 phan tu), tang 3 = woven trong.
      Vo thuong: offset theo phap tuyen. Goc bo: R - t >= R_IN_MIN thi offset theo ban kinh
      (vanh khan, nhu corner_annulus.m); neu khong (dau mui) offset huong ve "tieu diem"
      F = tam cung + phan giac * chieu day goc de khong suy bien ve tam cung.
  B3. Mat cat qua nho o dau truoc: chieu day bi gioi han <= TH_FILL * min(nua rong, nua cao),
      va giam tiep 10% moi lan den khi moi o tu giac cua mat cat deu loi, cung chieu.
  B4. Cac tram doc boom (trung rib, ranh gioi vung xep lop, ngam, dau duoi),
      noi hai tram lien tiep thanh phan tu khoi 8 nut.
  B5. Rib: tam day t_rib theo x, luoi ben trong mat trong vo dung bang noi suy Coons
      (4 canh = 4 doan giua cac diem giua goc bo) roi lam tron Laplace.
  B6. Kiem tra (Jacobian 8 goc, khoi luong theo TYPE), ve mat cat, ghi APDL.

Phan tu:
  SOLSH190: vo thuong, goc bo, rib (loi foam la mot lop trong section, nhu vo va rib canh chinh).
  Boom khong co khoi foam rieng (canh chinh dung SOLID185 cho foam bung dam va foam lap mep sau),
  nen file nay khong can SOLID185.

He toa do (nhu CATIA va main_boom.m): X doc boom ve phia duoi, Y sang phai, Z len. Don vi SI.

Chay:  py -3 gen_apdl_for_boom_SOLSH190.py   -> tao APDL_for_boom_SOLSH190.inp (o thu muc hien tai va OUT_DIRS)
       Ket qua ANSYS: boom_SOLSH190_results.txt (khoi luong, chuyen vi, tan so) va
       boom_SOLSH190_curves.txt (cot: mode (0 = tinh), x (m), UY, UZ tai moi tram) de so sanh MAC voi MATLAB.
       (dat cung thu muc voi toa_do_cac_mat_cat.txt va x_rib_boom.txt)

Ghi chu cho nguoi quen MATLAB:
  - Chi so bat dau tu 0; range(a, b) la a, a+1, ..., b-1 (khong gom b).
  - dict giong struct, list giong cell array mot chieu, tuple la list khong sua duoc.
  - Moi lop cua mot xep lop (layup) la mot bo (vat lieu, chieu day (m), goc (do)).
  - So hieu nut duoc cap theo thu tu nut duoc goi lan dau (ham get_node), nen KHONG doi
    thu tu cac vong lap tao phan tu neu muon giu nguyen so hieu nut.
"""
import os
import numpy as np


# =============================================================================
# 1. THAM SO
# =============================================================================
OUT = 'APDL_for_boom_SOLSH190.inp'
OUT_DIRS = ['.', r'E:\luan an\ve lai UAV - ANSYS\APDL boom SOLSH190']
RES = 'boom_SOLSH190_results'         # file ket qua APDL ghi ra (.txt)
RES_CURVE = 'boom_SOLSH190_curves'    # chuyen vi tinh va dang dao dong tai moi tram (.txt), dung de so sanh MAC
RES_SHAPE = 'boom_SOLSH190_shapes'    # UX UY UZ cua MOI nut (dong k = nut k) cho NMODE mode, dung ve mode shape 3D
OML_MAP = 'boom_SOLSH190_oml_nodes.txt'  # so hieu nut mat ngoai: dong j = tram j, cot i = cot i tren duong bao
PNG_PREFIX = 'boom_SOLSH190_section_x'
SECTION_FILE = 'toa_do_cac_mat_cat.txt'
RIB_FILE = 'x_rib_boom.txt'
dx = 0.04                             # buoc luoi doc boom lon nhat (m)
N_C = 6                               # so phan tu tren moi goc bo (so chan)
N_TOP = 8                             # so phan tu tren canh tren (= canh duoi)
N_S = 10                              # so phan tu tren thanh ben
N_T2 = 2                              # so phan tu chia tang loi theo chieu day
TH_FILL = 0.5                         # chieu day vo <= TH_FILL * min(nua rong, nua cao) cua mat cat
YC = 1.560                            # mat doi xung cua boom (m)
X_FIX = [0.160, 0.578]                # 2 vach dam canh: ngam toan bo nut cua tram
X_KV1 = 1.200                         # ranh gioi KV1/KV2 (m)
X_KV3 = 2.430                         # ranh gioi KV2/KV3 (m)
X_RIBC = 1.041196                     # rib dung loi F20 (rib C)
FY_EXT = 3197.8                       # luc ngang (N) tai dau duoi boom, nhu main_boom.m
G_ACC = 0.0                           # trong luong ban than (main_boom.m khong tinh)
NMODE = 10
PLOT_SECTIONS = True
SECTION_X = [-0.30, 0.369, 1.041196, 1.80, 3.0]   # mat cat can ve (m): mui, ngam, rib C, KV2, KV3
OUT_X = [-0.355, 0.0, 0.578, 1.0, 1.2, 1.5, 2.0, 2.43, 2.5, 3.0, 3.2999]

# Vat lieu (giong material_2D.m, ply.m): woven 400 g/m2 (2 lop +-45), UD 300 g/m2, loi = PVC_Foam.m
E1f = 230e9
E2f = 15e9
G12f = 27e9
nu12f = 0.2
Em = 2.9e9
num = 0.35
G12m = Em/2/(1 + num)
rhom = 1200.0
nu23f = 0.4                           # nhu gen_apdl_for_wing_SOLSH190.py (Foye)


def ply_props(rhof, vf):
    """Tinh chat 1 lop UD (vi co, nhu ply.m) + nu23, G23 theo Foye."""
    square_root_vf = np.sqrt(vf)
    E1 = E1f*vf + Em*(1 - vf)
    E2 = Em*((1 - square_root_vf) + square_root_vf/(1 - square_root_vf*(1 - Em/E2f)))
    G12 = G12m*((1 - square_root_vf) + square_root_vf/(1 - square_root_vf*(1 - G12m/G12f)))
    nu12 = nu12f*vf + num*(1 - vf)
    nu23 = vf*nu23f + (1 - vf)*(2*num - nu12*E2/E1)
    G23 = E2/(2*(1 + nu23))
    rho = rhof*vf + rhom*(1 - vf)
    return {'E1': E1, 'E2': E2, 'G12': G12, 'nu12': nu12, 'nu23': nu23, 'G23': G23, 'rho': rho}


# woven 400 g/m2: soi T700S, 63% soi theo khoi luong; moi woven = 2 lop UD +-45, moi lop 0.2 kg/m2
rhof_400 = 1810.0
m_mat_400 = 0.4/0.63*0.37
vf_400 = 0.4/rhof_400/(0.4/rhof_400 + m_mat_400/rhom)
P400 = ply_props(rhof_400, vf_400)
T400 = 0.4/2/rhof_400/vf_400          # chieu day 1 lop (nua tam woven) = t_woven trong material_2D.m (m)
# UD 300 g/m2: 67% soi theo khoi luong (t_UD trong material_2D.m)
rhof_300 = 1800.0
m_mat_300 = 0.3/0.67*0.33
vf_300 = 0.3/rhof_300/(0.3/rhof_300 + m_mat_300/rhom)
P300 = ply_props(rhof_300, vf_300)
T300 = 0.3/rhof_300/vf_300
# PVC foam (giong PVC_Foam.m, tu ANSYS): G = E/2/(1+nu) = 26.92 MPa
E_F = 70e6
NU_F = 0.3
RHO_F = 60.0


# =============================================================================
# 2. XEP LOP (giong cross_section_analysis_boom.m)
#    woven() = 1 woven (2 lop +-45, par_woven*ones(1,2)), ud() = 1 lop UD 0 do, foam = PVC.
#    Vung: 1 = KV1 (x <= 1.2), 2 = KV2 (<= 2.43), 3 = KV3 (doan duoi).
# =============================================================================
def woven(count=1):
    one_woven = [('C4', T400, 45.0), ('C4', T400, -45.0)]
    return one_woven*count            # nhan list voi so nguyen = lap lai list (giong repmat)


def ud(count=1):
    return [('U3', T300, 0.0)]*count


def foam(thickness):
    return [('F', thickness, 0.0)]


def layup_thickness(layup):
    total = 0
    for material, thickness, angle in layup:
        total = total + thickness
    return total


def zone(x):
    """Vung xep lop theo x (giong cross_section_analysis_boom.m)."""
    if x <= X_KV1:
        return 1
    if x <= X_KV3:
        return 2
    return 3


R_IN_MIN = 2.0e-3  # [m] ban kinh trong nho nhat de dung offset huong tam (vanh khan)

def tiers_of(zone_number, kind):
    """Xep lop 3 tang [ngoai, loi, trong] cua vo thuong ('skin') hoac goc bo ('corner')."""
    if kind == 'corner':
        if zone_number == 1:
            return [woven(), (woven() + ud(1))*10, woven(2)]    # KV1: 1woven/10(woven+UD)/2woven
        return [woven(), (woven() + ud(4))*3, woven(2)]         # KV2, KV3: 1woven/3(woven+4UD)/2woven
    if zone_number == 3:
        return [woven(), woven(12), woven()]                     # KV3: 14woven
    return [woven(), foam(0.005), woven()]                       # KV1, KV2: 1woven/F5/1woven


def rib_lam(x_rib):
    """Rib: 2woven/F10/2woven, rib C: loi F20 (nhu cross_section_analysis_boom.m)."""
    if abs(x_rib - X_RIBC) < 1e-4:
        return woven(2) + foam(0.020) + woven(2)
    return woven(2) + foam(0.010) + woven(2)


def cut_lam(layup, start, end):
    """Lay phan xep lop nam trong khoang chieu day [start, end] (m, tinh tu mat ngoai lop dau)."""
    result = []
    position = 0.0
    for material, thickness, angle in layup:
        a = max(position, start)
        b = min(position + thickness, end)
        if b - a > 1e-12:
            result.append((material, b - a, angle))
        position += thickness
    return result


def split_tiers(tiers):
    """Chia tang loi thanh N_T2 phan bang nhau theo chieu day -> list N_T2 + 2 xep lop."""
    middle = tiers[1]
    total = layup_thickness(middle)
    parts = []
    for part in range(N_T2):
        parts.append(cut_lam(middle, total*part/N_T2, total*(part + 1)/N_T2))
    return [tiers[0]] + parts + [tiers[2]]


def fit_lam(layup, target):
    """Thu xep lop ve chieu day target: giam foam truoc, het foam moi thu nho cac lop con lai.
    Giu nguyen neu target >= chieu day hien co, hoac xep lop chi co mot loai vat lieu
    (khi do ANSYS tu co gian deu cac lop)."""
    excess = layup_thickness(layup) - target
    materials = set()
    for material, thickness, angle in layup:
        materials.add(material)
    if excess <= 1e-9 or len(materials) < 2:
        return layup
    foam_thickness = 0
    for material, thickness, angle in layup:
        if material == 'F':
            foam_thickness = foam_thickness + thickness
    if foam_thickness - excess > 1e-6:
        factor = (foam_thickness - excess)/foam_thickness
        result = []
        for material, thickness, angle in layup:
            if material == 'F':
                result.append((material, thickness*factor, angle))
            else:
                result.append((material, thickness, angle))
        return result
    without_foam = []
    for material, thickness, angle in layup:
        if material != 'F':
            without_foam.append((material, thickness, angle))
    factor = target/layup_thickness(without_foam)
    result = []
    for material, thickness, angle in without_foam:
        result.append((material, thickness*factor, angle))
    return result


# =============================================================================
# 3. MAT CAT MAU (giong main_boom.m)
# =============================================================================
SAMPLES = np.loadtxt(SECTION_FILE).reshape(-1, 16, 3)/1000      # [mat cat, diem, (x y z)] (m)
X_SAMPLE = SAMPLES[:, 0, 0]
X_START = X_SAMPLE[0]
X_END = X_SAMPLE[-1]
X_RIBS = np.loadtxt(RIB_FILE)/1000
RIBS = []                             # rib that (khong tinh 2 vach o diem ngam, nhu main_boom.m)
for x_rib in X_RIBS:
    if min(abs(x_rib - x_fix) for x_fix in X_FIX) > 1e-4:
        RIBS.append(float(x_rib))


def half_section(x):
    """Nua mat cat 16 diem [Y, Z] (m) tai x, noi suy tuyen tinh nhu interp1 trong main_boom.m."""
    points = np.zeros((16, 2))
    for i in range(16):
        points[i, 0] = np.interp(x, X_SAMPLE, SAMPLES[:, i, 1])
        points[i, 1] = np.interp(x, X_SAMPLE, SAMPLES[:, i, 2])
    return points


def fit_circle(points):
    """Tam va ban kinh duong tron qua cac diem (binh phuong toi thieu dai so)."""
    A = np.column_stack([2*points[:, 0], 2*points[:, 1], np.ones(len(points))])
    b = (points**2).sum(axis=1)
    c = np.linalg.lstsq(A, b, rcond=None)[0]
    return c[:2], np.sqrt(c[2] + c[0]**2 + c[1]**2)


class Arc:
    """Cung tron tu diem P0 (s = 0) den P1 (s = 1), quay theo goc ngan nhat."""
    def __init__(self, center, radius, P0, P1):
        self.c = center
        self.r = radius
        self.a0 = np.arctan2(P0[1] - center[1], P0[0] - center[0])
        a1 = np.arctan2(P1[1] - center[1], P1[0] - center[0])
        self.da = (a1 - self.a0 + np.pi) % (2*np.pi) - np.pi

    def at(self, s):
        angle = self.a0 + self.da*s
        return self.c + self.r*np.array([np.cos(angle), np.sin(angle)])


def mirror(point):
    return np.array([2*YC - point[0], point[1]])


# =============================================================================
# 4. B1 - CAU TRUC COT TREN DUONG BAO (chung cho moi tram)
#    Duong bao kin, cot i = 0 .. NC-1, phan tu vo i nam giua cot i va (i+1) % NC.
#    Cot 0 = diem giua goc tren-trong (TL). 4 canh cua mien Coons (dung cho rib):
#      tren : cot 0 .. NT           (TL -> TR, theo +Y)
#      phai : cot NT .. NT+NSD      (TR -> BR, di xuong, phia ngoai Y > YC)
#      duoi : cot NT+NSD .. 2NT+NSD (BR -> BL)
#      trai : cot 2NT+NSD .. NC     (BL -> TL, phia trong Y < YC)
# =============================================================================
assert N_C % 2 == 0
H = N_C//2
NT = N_C + N_TOP
NSD = N_C + N_S
# (so phan tu, loai, goc bo) cua 12 doan theo thu tu tren duong bao
PIECES = [(H, 'corner', 'TL'), (N_TOP, 'skin', None), (H, 'corner', 'TR'),
          (H, 'corner', 'TR'), (N_S, 'skin', None), (H, 'corner', 'BR'),
          (H, 'corner', 'BR'), (N_TOP, 'skin', None), (H, 'corner', 'BL'),
          (H, 'corner', 'BL'), (N_S, 'skin', None), (H, 'corner', 'TL')]
SEG = []                              # SEG[i] = (loai, goc bo) cua phan tu vo i
for count, kind, fillet in PIECES:
    for n in range(count):
        SEG.append((kind, fillet))
NC = len(SEG)
assert NC == 2*NT + 2*NSD

# COLREG[i] = vung "manh" nhat cua hai phan tu ke cot i (goc bo > vo thuong)
COLREG = []
for i in range(NC):
    left = SEG[(i - 1) % NC]
    right = SEG[i]
    if left[0] == 'corner':
        COLREG.append(left)
    else:
        COLREG.append(right)

LEVELS = 3 + N_T2                     # so muc nut theo chieu day: 0 = OML ... INNER_LEVEL
INNER_LEVEL = LEVELS - 1


def top_col(a):
    return a


def right_col(b):
    return NT + NSD - b


def bottom_col(a):
    return 2*NT + NSD - a


def left_col(b):
    return (2*NT + NSD + b) % NC


# =============================================================================
# 5. B1, B2, B3 - MAT CAT TAI MOT TRAM
# =============================================================================
def outer_ring(x):
    """Duong bao ngoai (NC x 2) [Y, Z] va thong tin 4 goc bo tai x."""
    P = half_section(x)
    centerTL, radiusTL = fit_circle(P[1:8])        # diem 2..8
    centerBL, radiusBL = fit_circle(P[8:15])       # diem 9..15
    arcs = {'TL': Arc(centerTL, radiusTL, P[1], P[7]),                 # s = 0 tai diem 2, s = 1 tai diem 8
            'BL': Arc(centerBL, radiusBL, P[8], P[14]),                # s = 0 tai diem 9, s = 1 tai diem 15
            'TR': Arc(mirror(centerTL), radiusTL, mirror(P[1]), mirror(P[7])),
            'BR': Arc(mirror(centerBL), radiusBL, mirror(P[8]), mirror(P[14]))}

    def line(A, B, count):
        return [A + (B - A)*n/count for n in range(count)]

    def arc(name, s0, s1, count):
        return [arcs[name].at(s0 + (s1 - s0)*n/count) for n in range(count)]

    ring = []
    ring += arc('TL', 0.5, 0.0, H)
    ring += line(P[1], mirror(P[1]), N_TOP)
    ring += arc('TR', 0.0, 0.5, H)
    ring += arc('TR', 0.5, 1.0, H)
    ring += line(mirror(P[7]), mirror(P[8]), N_S)
    ring += arc('BR', 0.0, 0.5, H)
    ring += arc('BR', 0.5, 1.0, H)
    ring += line(mirror(P[14]), P[14], N_TOP)
    ring += arc('BL', 1.0, 0.5, H)
    ring += arc('BL', 0.5, 0.0, H)
    ring += line(P[8], P[7], N_S)
    ring += arc('TL', 1.0, 0.5, H)
    ring = np.array(ring)
    assert len(ring) == NC
    return ring, arcs


def station(x):
    """Toan bo hinh hoc mat cat tai mot tram x. Tra ve dict:
      x, zone, OML (NC x 2), DIRS (NC x 2), TH (NC x LEVELS-1) chieu day cac tang,
      POS (NC x LEVELS x 3) toa do nut cac muc (0 = OML, 1 = sau woven ngoai,
          2 .. 1+N_T2 = trong tang loi, INNER_LEVEL = mat trong), capped = True neu bi gioi han chieu day.
    """
    zone_number = zone(x)
    OML, arcs = outer_ring(x)
    half_width = (OML[:, 0].max() - OML[:, 0].min())/2
    half_height = (OML[:, 1].max() - OML[:, 1].min())/2
    available = TH_FILL*min(half_width, half_height)
    center = np.array([YC, (OML[:, 1].max() + OML[:, 1].min())/2])
    while True:
        TH, directions, POS, capped = _build_levels(x, zone_number, OML, arcs, available, center)
        if sections_valid(POS):
            break
        available = 0.9*min(available, TH.sum(axis=1).max())     # mat cat qua nho: giam chieu day den khi hop le
    return {'x': x, 'zone': zone_number, 'OML': OML, 'DIRS': directions, 'TH': TH, 'POS': POS,
            'capped': capped}


def sections_valid(POS):
    """True neu moi o tu giac (cot i..i+1, muc l..l+1) trong mat phang mat cat deu loi va cung chieu."""
    YZ = POS[:, :, 1:]
    signs = []
    for i in range(NC):
        i1 = (i + 1) % NC
        for level in range(LEVELS - 1):
            quad = [YZ[i, level], YZ[i1, level], YZ[i1, level + 1], YZ[i, level + 1]]
            for k in range(4):
                a = quad[(k + 1) % 4] - quad[k]
                b = quad[(k - 1) % 4] - quad[k]
                signs.append(np.sign(a[0]*b[1] - a[1]*b[0]))
    return abs(sum(signs)) == len(signs)


def _build_levels(x, zone_number, OML, arcs, available, center):
    """Chieu day cac tang, huong offset va toa do nut cac muc tai mot tram (voi gioi han available)."""

    TH = np.zeros((NC, LEVELS - 1))
    capped = False
    for i in range(NC):
        kind, fillet = COLREG[i]
        tiers = tiers_of(zone_number, kind)
        t1 = layup_thickness(tiers[0])
        t2 = layup_thickness(tiers[1])
        t3 = layup_thickness(tiers[2])
        if t1 + t2 + t3 > available:
            capped = True
            if any(material == 'F' for material, thickness, angle in tiers[1]):
                t2 = max(available - t1 - t3, 0.2*available)
            if t1 + t2 + t3 > available:
                factor = available/(t1 + t2 + t3)
                t1, t2, t3 = t1*factor, t2*factor, t3*factor
        TH[i] = [t1] + [t2/N_T2]*N_T2 + [t3]

    directions = np.zeros((NC, 2))
    for i in range(NC):
        kind, fillet = COLREG[i]
        if kind == 'corner':
            # huong ve tieu diem F = tam cung + phan giac * chieu day goc
            # R - t >= R_IN_MIN: offset theo ban kinh ve tam cung -> goc la vanh khan
            # dung nhu MATLAB (corner_annulus.m); neu khong: huong ve 'tieu diem'
            # F = tam cung + phan giac * chieu day goc (tranh phan tu suy bien)
            a = arcs[fillet]
            if a.r - TH[i].sum() >= R_IN_MIN:
                d = a.c - OML[i]
            else:
                middle = a.at(0.5)
                bisector = (a.c - middle)/np.linalg.norm(a.c - middle)
                focus = a.c + bisector*TH[i].sum()
                d = focus - OML[i]
        else:
            tangent = OML[(i + 1) % NC] - OML[(i - 1) % NC]
            d = np.array([tangent[1], -tangent[0]])
            if np.dot(d, center - OML[i]) < 0:
                d = -d
        directions[i] = d/np.linalg.norm(d)

    POS = np.zeros((NC, LEVELS, 3))
    for i in range(NC):
        depth = np.concatenate([[0.0], np.cumsum(TH[i])])        # cumsum giong MATLAB
        for level in range(LEVELS):
            y, z = OML[i] + directions[i]*depth[level]
            POS[i, level] = (x, y, z)
    return TH, directions, POS, capped


# =============================================================================
# 6. B4 - CAC TRAM DOC BOOM
# =============================================================================
rib_intervals = []                    # (x dau, x cuoi, x rib) - khoang x ma rib chiem
for x_rib in RIBS:
    thickness = layup_thickness(rib_lam(x_rib))
    rib_intervals.append((x_rib - thickness/2, x_rib + thickness/2, x_rib))

key_positions = [X_START, X_END, X_KV1, X_KV3] + list(X_FIX)
for start, end, x_rib in rib_intervals:
    key_positions.append(start)
    key_positions.append(end)
key_set = set()
for value in key_positions:
    key_set.add(round(value, 9))
key_positions = sorted(key_set)

X = [key_positions[0]]
for index in range(len(key_positions) - 1):
    start = key_positions[index]
    end = key_positions[index + 1]
    number_of_steps = int(np.ceil((end - start)/dx - 1e-9))
    X.extend(np.linspace(start, end, number_of_steps + 1)[1:])
X = np.array(X)
NS = len(X)
STA = []
for x_station in X:
    STA.append(station(x_station))


def rib_of_bay(j):
    """(x dau, x cuoi, x rib) cua rib chua trung diem khoang [X[j], X[j+1]]; None neu khong co rib."""
    x_middle = (X[j] + X[j + 1])/2
    for start, end, x_rib in rib_intervals:
        if start < x_middle < end:
            return start, end, x_rib
    return None


# =============================================================================
# 7. NUT
# =============================================================================
node_ids = {}
node_xyz = []


def get_node(key, xyz):
    """So hieu nut theo khoa (tuple), tao nut moi neu chua co. Cung khoa -> cung nut."""
    if key not in node_ids:
        node_xyz.append(np.array(xyz, dtype=float))
        node_ids[key] = len(node_xyz)
    return node_ids[key]


def skin_node(j, i, level):
    """Nut tren vo: tram j, cot i (lay mod NC), muc level (0 = OML ... INNER_LEVEL)."""
    i = i % NC
    return get_node(('skin', j, i, level), STA[j]['POS'][i, level])


RIB_GRID = {}                         # RIB_GRID[j] = toa do (NT+1, NSD+1, 3) luoi rib tai tram j
N_SMOOTH = 300                        # so vong lam tron Laplace cho luoi rib


def rib_grid(j):
    """Toa do luoi rib tai tram j: bien = mat trong vo, ben trong = noi suy Coons roi lam tron Laplace
    (giu bien co dinh) de luoi khong bi gap o cac goc bo day."""
    if j in RIB_GRID:
        return RIB_GRID[j]
    inner = STA[j]['POS'][:, INNER_LEVEL]
    G = np.zeros((NT + 1, NSD + 1, 3))
    for a in range(NT + 1):
        G[a, 0] = inner[bottom_col(a)]
        G[a, NSD] = inner[top_col(a)]
    for b in range(NSD + 1):
        G[0, b] = inner[left_col(b)]
        G[NT, b] = inner[right_col(b)]
    for a in range(1, NT):
        for b in range(1, NSD):
            u = a/NT
            v = b/NSD
            G[a, b] = ((1 - v)*G[a, 0] + v*G[a, NSD] + (1 - u)*G[0, b] + u*G[NT, b]
                       - ((1 - u)*(1 - v)*G[0, 0] + u*(1 - v)*G[NT, 0] + (1 - u)*v*G[0, NSD] + u*v*G[NT, NSD]))
    for iteration in range(N_SMOOTH):
        G[1:-1, 1:-1] = 0.25*(G[2:, 1:-1] + G[:-2, 1:-1] + G[1:-1, 2:] + G[1:-1, :-2])
    RIB_GRID[j] = G
    return G


def rib_grid_node(j, a, b):
    """Nut luoi rib tai tram j: a = 0..NT theo chieu ngang, b = 0..NSD tu duoi len.
    Bien = nut mat trong vo (dung chung nut), ben trong = nut moi."""
    if b == 0:
        return skin_node(j, bottom_col(a), INNER_LEVEL)
    if b == NSD:
        return skin_node(j, top_col(a), INNER_LEVEL)
    if a == 0:
        return skin_node(j, left_col(b), INNER_LEVEL)
    if a == NT:
        return skin_node(j, right_col(b), INNER_LEVEL)
    return get_node(('rib', j, a, b), rib_grid(j)[a, b])


# =============================================================================
# 8. PHAN TU KHOI 8 NUT
# =============================================================================
TYPE_NAME = {1: f'Vo thuong ({N_T2 + 2} tang)', 2: f'Goc bo ({N_T2 + 2} tang)', 3: 'Rib'}
elements = []


def add_hex(element_type, layup, esys, bottom, top):
    """Them mot phan tu khoi 8 nut. bottom: I, J, K, L (lop 1 nam o mat nay); top: M, N, O, P.
    esys: 11 = cuc bo, truc x // X tong the (0 do doc boom); 12 = cuc bo cho rib (0 do theo Y).
    Luu y: ESYS 0 KHONG dung duoc cho vo vi SOLSH190 khi do lay truc x theo canh I-J (chay vong theo chu vi)."""
    elements.append({'type': element_type, 'layup': layup, 'esys': esys, 'nodes': list(bottom) + list(top)})


def skin_face(j, i, level):
    """4 nut [(j, i), (j, i+1), (j+1, i+1), (j+1, i)] o muc level."""
    return [skin_node(j, i, level), skin_node(j, i + 1, level),
            skin_node(j + 1, i + 1, level), skin_node(j + 1, i, level)]


def rib_face(j, a, b):
    return [rib_grid_node(j, a, b), rib_grid_node(j, a + 1, b),
            rib_grid_node(j, a + 1, b + 1), rib_grid_node(j, a, b + 1)]


def tier_lam(j, i, tier, layup):
    """Xep lop cua phan tu tang vo, chinh theo chieu day trung binh 4 goc (lam tron 0.01 mm)."""
    i1 = (i + 1) % NC
    thickness = (STA[j]['TH'][i, tier] + STA[j]['TH'][i1, tier]
                 + STA[j + 1]['TH'][i, tier] + STA[j + 1]['TH'][i1, tier])/4
    return fit_lam(layup, round(thickness, 5))


for j in range(NS - 1):
    zone_number = zone((X[j] + X[j + 1])/2)
    # --- vo: N_T2 + 2 tang (xep lop tu ngoai vao trong)
    for i in range(NC):
        kind, fillet = SEG[i]
        layups = split_tiers(tiers_of(zone_number, kind))
        if kind == 'skin':
            skin_type = 1
        else:
            skin_type = 2
        for tier in range(LEVELS - 1):
            add_hex(skin_type, tier_lam(j, i, tier, layups[tier]), 11, skin_face(j, i, tier), skin_face(j, i, tier + 1))
    # --- rib: tam day theo x, luoi Coons ben trong mat trong vo
    rib = rib_of_bay(j)
    if rib is not None:
        rib_start, rib_end, x_rib = rib
        layup = cut_lam(rib_lam(x_rib), X[j] - rib_start, X[j + 1] - rib_start)
        for a in range(NT):
            for b in range(NSD):
                add_hex(3, layup, 12, rib_face(j, a, b), rib_face(j + 1, a, b))


# =============================================================================
# 9. B6 - KIEM TRA: JACOBIAN, KHOI LUONG THEO TYPE
# =============================================================================
XYZ = np.array(node_xyz)
TETS = [(0, 1, 3, 4), (1, 2, 3, 6), (1, 4, 5, 6), (3, 4, 6, 7), (1, 3, 4, 6)]


def row_dot(a, b):
    return np.einsum('ij,ij->i', a, b)


def corner_jacobians(connectivity):
    """Tich hon hop 3 canh di ra tu moi goc, mang (n x 8). Tat ca > 0 -> phan tu hop le."""
    P = XYZ[connectivity - 1]
    result = []
    for q in range(4):
        next_corner = (q + 1) % 4
        previous_corner = (q - 1) % 4
        bottom = row_dot(np.cross(P[:, next_corner] - P[:, q], P[:, previous_corner] - P[:, q]), P[:, 4 + q] - P[:, q])
        top = row_dot(np.cross(P[:, 4 + previous_corner] - P[:, 4 + q], P[:, 4 + next_corner] - P[:, 4 + q]),
                      P[:, q] - P[:, 4 + q])
        result.append(bottom)
        result.append(top)
    return np.column_stack(result)


def tet_volumes(connectivity):
    P = XYZ[connectivity - 1]
    volume = 0.0
    for a, b, d, e in TETS:
        volume = volume + row_dot(np.cross(P[:, b] - P[:, a], P[:, d] - P[:, a]), P[:, e] - P[:, a])/6
    return volume


def orient_elements():
    """Dao vong nut cac phan tu co the tich am (giu mat duoi / mat tren, giu chieu xep lop)."""
    connectivity = []
    for element in elements:
        connectivity.append(element['nodes'])
    connectivity = np.array(connectivity, dtype=np.int64)
    flip = corner_jacobians(connectivity).sum(axis=1) < 0
    connectivity[flip] = connectivity[flip][:, [0, 3, 2, 1, 4, 7, 6, 5]]
    for n in np.nonzero(flip)[0]:
        elements[n]['nodes'] = list(connectivity[n])
    return connectivity


RHO = {'C4': P400['rho'], 'U3': P300['rho'], 'F': RHO_F}


def density(layup):
    total = 0
    for material, thickness, angle in layup:
        total = total + RHO[material]*thickness
    return total/layup_thickness(layup)


CONN = orient_elements()
JAC = corner_jacobians(CONN)
VOL = tet_volumes(CONN)
ETYPE = np.array([element['type'] for element in elements])
RHO_E = np.array([density(element['layup']) for element in elements])

bad = np.nonzero(JAC.min(axis=1) <= 0)[0]
for n in bad[:10]:
    center = XYZ[CONN[n] - 1].mean(axis=0)
    print(f'  Phan tu meo: TYPE {ETYPE[n]} tai x, y, z = {np.round(center*1000, 2)} mm')
BAD_OK = True  # tam
#assert len(bad) == 0, f'{len(bad)} phan tu co Jacobian <= 0'

mass_type = {}
n_type = {}
for element_type in TYPE_NAME:
    is_this_type = ETYPE == element_type
    if is_this_type.any():
        mass_type[element_type] = float((VOL*RHO_E)[is_this_type].sum())
        n_type[element_type] = int(is_this_type.sum())


def station_nodes(j):
    """Moi nut vo (moi muc) va nut rib (neu co) tai tram j."""
    result = []
    for i in range(NC):
        for level in range(LEVELS):
            result.append(skin_node(j, i, level))
    for key, number in node_ids.items():
        if key[0] == 'rib' and key[1] == j:
            result.append(number)
    return result


# =============================================================================
# 10. VE MAT CAT (kiem tra hinh hoc)
# =============================================================================
TYPE_COLOR = {1: '#2a78d6', 2: '#eda100', 3: '#6250d6'}


def plot_section(x_target):
    """Ve mat cat cac phan tu tai tram gan x_target nhat: toan mat cat, goc tren-trong, goc duoi-trong."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon, Patch

    j = int(np.argmin(abs(X - x_target)))
    x_station = X[j]
    side = 1 if j < NS - 1 else -1
    polygons = []
    for n in range(len(elements)):
        P = XYZ[CONN[n] - 1]
        on_station = P[np.abs(P[:, 0] - x_station) < 1e-9]
        if len(on_station) != 4 or np.sign(P[:, 0].mean() - x_station) != side:
            continue
        yz = on_station[:, [1, 2]]*1000
        center = yz.mean(axis=0)
        order = np.argsort(np.arctan2(yz[:, 1] - center[1], yz[:, 0] - center[0]))
        polygons.append((elements[n]['type'], yz[order]))
    OML = STA[j]['OML']*1000
    corner_TL = OML[0]
    corner_BL = OML[bottom_col(0)]
    views = [('Toan mat cat', None), ('Goc tren (phia trong)', corner_TL), ('Goc duoi (phia trong)', corner_BL)]
    fig, axes = plt.subplots(1, 3, figsize=(15, 5.5), gridspec_kw={'width_ratios': [1.3, 1, 1]})
    for ax, (title, focus_point) in zip(axes, views):
        for element_type, points in sorted(polygons, key=lambda polygon: polygon[0] != 3):
            alpha = 0.5 if element_type == 3 else 1.0
            ax.add_patch(Polygon(points, fc=TYPE_COLOR[element_type], ec='#0b0b0b',
                                 lw=0.15 if focus_point is None else 0.4, alpha=alpha))
        ax.set_aspect('equal')
        ax.autoscale_view()
        if focus_point is not None:
            ax.set_xlim(focus_point[0] - 35, focus_point[0] + 35)
            ax.set_ylim(focus_point[1] - 35, focus_point[1] + 35)
        ax.set_title(f'{title}, x = {x_station*1000:.1f} mm (KV{STA[j]["zone"]})', fontsize=10)
        ax.set_xlabel('Y (mm)')
        ax.set_ylabel('Z (mm)')
        ax.grid(True, color='#e5e4df', lw=0.5)
        ax.set_axisbelow(True)
    used_types = sorted(set(polygon[0] for polygon in polygons))
    axes[0].legend(handles=[Patch(fc=TYPE_COLOR[t], label=f'TYPE {t}: {TYPE_NAME[t]}') for t in used_types],
                   loc='upper center', bbox_to_anchor=(0.5, -0.12), ncol=3, fontsize=8, frameon=False)
    fig.tight_layout()
    file_name = f'{PNG_PREFIX}{round(x_station*1000):05d}.png'
    fig.savefig(file_name, dpi=170)
    plt.close(fig)
    return file_name


if PLOT_SECTIONS:
    for x_target in SECTION_X:
        print('Da ve mat cat:', plot_section(x_target))


# =============================================================================
# 11. GHI APDL
# =============================================================================
J_END = NS - 1
# Luc ngang Fy tai dau duoi: chia cho cac nut mat ngoai (muc 0) theo chieu dai chu vi lan can,
# hop luc dat tai trong tam chu vi (giong z_load trong main_boom.m)
OML_END = STA[J_END]['OML']
edge_lengths = np.linalg.norm(np.roll(OML_END, -1, axis=0) - OML_END, axis=1)
tributary = 0.5*(edge_lengths + np.roll(edge_lengths, 1))
load_nodes = [(skin_node(J_END, i, 0), FY_EXT*tributary[i]/tributary.sum()) for i in range(NC)]

# 4 nut dai dien moi tram (mat ngoai: giua canh tren, giua canh duoi, giua 2 thanh ben) de lay chuyen vi truc dam
CURVE_COLUMNS = [top_col(NT//2), bottom_col(NT//2), left_col(NSD//2), right_col(NSD//2)]
curve_nodes = []
for j in range(NS):
    curve_nodes.append([skin_node(j, i, 0) for i in CURVE_COLUMNS])


def write_curve_block(indent=''):
    """Ghi UY, UZ trung binh 4 nut dai dien tai moi tram (dung trong *DO cua dao dong rieng)."""
    for j in range(NS):
        apdl.append(f'{indent}UYS=0')
        apdl.append(f'{indent}UZS=0')
        for node_number in curve_nodes[j]:
            apdl.append(f'{indent}*GET,UN,NODE,{node_number},U,Y')
            apdl.append(f'{indent}UYS=UYS+UN')
            apdl.append(f'{indent}*GET,UN,NODE,{node_number},U,Z')
            apdl.append(f'{indent}UZS=UZS+UN')
        apdl.append(f'{indent}XST={X[j]:.5f}')
        apdl.append(f'{indent}UYM=UYS/4')
        apdl.append(f'{indent}UZM=UZS/4')
        apdl.append(f'{indent}*VWRITE,MD,XST,UYM,UZM')
        apdl.append(f"{indent}(F4.0,1X,F9.5,1X,E14.6,1X,E14.6)")


output_stations = []
for x_output in OUT_X:
    j = int(np.argmin(abs(X - x_output)))
    output_stations.append((X[j], station_nodes(j)))

for x_fix in X_FIX:
    assert np.min(abs(X - x_fix)) < 1e-9

SECS = {}


def secid(layup):
    key = tuple((material, round(thickness, 10), angle) for material, thickness, angle in layup)
    if key not in SECS:
        SECS[key] = len(SECS) + 1
    return SECS[key]


MATID = {'C4': 1, 'U3': 2, 'F': 3}
apdl = []


def write_fix():
    """Ngam toan bo nut tai 2 tram x = X_FIX (vach dam canh)."""
    first = True
    for x_fix in X_FIX:
        selection = 'S' if first else 'A'
        apdl.append(f'NSEL,{selection},LOC,X,{x_fix-1e-5},{x_fix+1e-5}')
        first = False
    apdl.append('D,ALL,ALL')
    apdl.append('NSEL,ALL')


apdl.append('! =====================================================================')
apdl.append('! Mo hinh KHOI nhieu lop boom phai - sinh tu gen_apdl_for_boom_SOLSH190.py')
apdl.append(f'! 17 mat cat mau (toa_do_cac_mat_cat.txt), x = {X_START*1000:.1f} .. {X_END*1000:.1f} mm, '
            f'ngam tai x = {X_FIX[0]*1000:.0f} va {X_FIX[1]*1000:.0f} mm')
apdl.append('! Don vi SI (m, kg, N, Pa).  X: doc boom ve phia duoi, Y: sang phai, Z: len')
apdl.append(f'! Vo = {N_T2 + 2} tang (woven ngoai / loi chia {N_T2} / woven trong); goc bo KV1: 1woven/10(woven+UD)/2woven, KV2-3: 1woven/3(woven+4UD)/2woven')
apdl.append(f'! Vung xep lop: KV1 x <= {X_KV1*1000:.0f} mm, KV2 <= {X_KV3*1000:.0f} mm, KV3 doan duoi')
apdl.append('! SOLSH190: lop 1 o mat I-J-K-L (mat ngoai cua vo, mat truoc cua rib)')
apdl.append('! Huong 0 do: vo theo truc X tong the (LOCAL 11); rib theo truc Y (LOCAL 12)')
apdl.append('! =====================================================================')
apdl.append('FINISH')
apdl.append('/CLEAR,NOSTART')
apdl.append('/TITLE,Right boom - layered solid model (SOLSH190)')
apdl.append('/PREP7')
apdl.append('/NERR,200,10000')
for element_type in TYPE_NAME:
    apdl.append(f'ET,{element_type},SOLSH190')
for element_type in TYPE_NAME:
    apdl.append(f'! TYPE {element_type}: {TYPE_NAME[element_type]}')
apdl.append('!')
for material_id, name, props in ((1, 'lop +-45 cua woven 400 g/m2 (T700S/epoxy, ply.m)', P400),
                                 (2, 'lop UD 300 g/m2 (T700S/epoxy, ply.m)', P300)):
    apdl.append(f'! --- Vat lieu {material_id}: {name}; nu23, G23 theo Foye')
    apdl.append(f"MP,EX,{material_id},{props['E1']:.6e}")
    apdl.append(f"MP,EY,{material_id},{props['E2']:.6e}")
    apdl.append(f"MP,EZ,{material_id},{props['E2']:.6e}")
    apdl.append(f"MP,PRXY,{material_id},{props['nu12']:.6f}")
    apdl.append(f"MP,PRYZ,{material_id},{props['nu23']:.6f}")
    apdl.append(f"MP,PRXZ,{material_id},{props['nu12']:.6f}")
    apdl.append(f"MP,GXY,{material_id},{props['G12']:.6e}")
    apdl.append(f"MP,GYZ,{material_id},{props['G23']:.6e}")
    apdl.append(f"MP,GXZ,{material_id},{props['G12']:.6e}")
    apdl.append(f"MP,DENS,{material_id},{props['rho']:.4f}")
apdl.append('! --- Vat lieu 3: foam PVC (PVC_Foam.m), dang huong, G = E/2/(1+nu)')
apdl.append(f'MP,EX,3,{E_F:.6e}')
apdl.append(f'MP,PRXY,3,{NU_F}')
apdl.append(f'MP,DENS,3,{RHO_F}')
apdl.append(f'! Chieu day 1 lop: woven/2 = {T400*1e3:.5f} mm (woven = 2 lop +-45), UD = {T300*1e3:.5f} mm')
apdl.append('!')
apdl.append('! --- He toa do dinh huong: LOCAL 11 truc x // X tong the (vo); LOCAL 12 truc x // Y tong the (rib)')
apdl.append('! (ESYS 0 cua SOLSH190 lay truc x theo canh I-J nen khong dung cho vo)')
apdl.append('LOCAL,11,0,0,0,0,0,0,0')
apdl.append('LOCAL,12,0,0,0,0,90')
apdl.append('CSYS,0')
apdl.append('!')

element_rows = []
for element in elements:
    element_rows.append({'type': element['type'], 'section': secid(element['layup']), 'esys': element['esys'],
                         'nodes': element['nodes']})

apdl.append('! --- Section (SECDATA: lop 1 = mat duoi I-J-K-L cua phan tu)')
for layup in SECS:
    apdl.append(f'SECTYPE,{SECS[layup]},SHELL')
    for material, thickness, angle in layup:
        apdl.append(f'SECDATA,{thickness:.8f},{MATID[material]},{angle:.1f},3')
apdl.append('!')
apdl.append('! --- Nut')
for index in range(len(node_xyz)):
    x, y, z = node_xyz[index]
    apdl.append(f'N,{index + 1},{x:.7f},{y:.7f},{z:.7f}')
apdl.append('!')
apdl.append('! --- Phan tu')


def element_sort_key(row):
    return (row['type'], row['section'], row['esys'])


current_key = None
for row in sorted(element_rows, key=element_sort_key):
    if element_sort_key(row) != current_key:
        apdl.append(f"TYPE,{row['type']}")
        apdl.append(f"SECNUM,{row['section']}")
        apdl.append(f"ESYS,{row['esys']}")
        current_key = element_sort_key(row)
    apdl.append('E,' + ','.join(str(node_number) for node_number in row['nodes']))
apdl.append('ESYS,0')
apdl.append('/VUP,1,Z')
apdl.append('/VIEW,1,-1,-1,1')
apdl.append('/AUTO,1')
apdl.append('EPLOT')
apdl.append('FINISH')
apdl.append('!')

apdl.append('! =================== 1. Phan tich tinh: luc ngang Fy tai dau duoi ===================')
apdl.append('/SOLU')
apdl.append('ANTYPE,STATIC')
apdl.append('IRLF,-1                 ! in "PRECISE MASS SUMMARY" va khoi luong theo TYPE trong output')
write_fix()
if G_ACC:
    apdl.append(f'ACEL,0,0,{G_ACC}')
apdl.append(f'! Fy = {FY_EXT} N tai x = {X_END*1000:.1f} mm, chia cho {NC} nut mat ngoai theo chieu dai chu vi lan can')
for node_number, force in load_nodes:
    apdl.append(f'F,{node_number},FY,{force:.6f}')
apdl.append('SOLVE')
apdl.append('*GET,MTOT,ELEM,0,MTOT,X  ! tong khoi luong mo hinh (can IRLF,-1 truoc SOLVE)')
apdl.append('FINISH')
apdl.append('/POST1')
apdl.append('SET,LAST')
apdl.append(f'*CFOPEN,{RES},txt')
apdl.append('*VWRITE,MTOT')
apdl.append("('Tong khoi luong boom: ',F10.3,' kg')")
apdl.append('*VWRITE')
apdl.append("('Chuyen vi trung binh cac nut cua mat cat (mm)')")
for x_station, nodes in output_stations:
    for name, component in (('UYS', 'Y'), ('UZS', 'Z')):
        apdl.append(f'{name}=0')
        for node_number in nodes:
            apdl.append(f'*GET,UN,NODE,{node_number},U,{component}')
            apdl.append(f'{name}={name}+UN')
    apdl.append(f'UYM=UYS/{len(nodes)}*1000')
    apdl.append(f'UZM=UZS/{len(nodes)}*1000')
    apdl.append(f'XST={x_station:.4f}')
    apdl.append('*VWRITE,XST,UYM,UZM')
    apdl.append("('  x = ',F8.4,' m   UY = ',F10.4,' mm   UZ = ',F10.4,' mm')")
apdl.append('*CFCLOS')
apdl.append('! --- duong chuyen vi tinh tai moi tram (MD = 0), dung so sanh voi mo hinh dam')
apdl.append(f'*CFOPEN,{RES_CURVE},txt')
apdl.append('MD=0')
write_curve_block()
apdl.append('*CFCLOS')
apdl.append('FINISH')
apdl.append('!')

apdl.append('! =================== 2. Phan tich dao dong rieng ===================')
apdl.append('/SOLU')
apdl.append('ANTYPE,MODAL,NEW')
apdl.append('FDELE,ALL,ALL')
apdl.append('ACEL,0,0,0')
write_fix()
apdl.append(f'MODOPT,LANB,{NMODE}')
apdl.append(f'MXPAND,{NMODE}')
apdl.append('SOLVE')
apdl.append('FINISH')
apdl.append('/POST1')
apdl.append('SET,LIST')
apdl.append(f'*CFOPEN,{RES},txt,,APPEND')
apdl.append('*VWRITE')
apdl.append("('Tan so rieng (Hz)')")
apdl.append(f'*DO,II,1,{NMODE}')
apdl.append('*GET,FRQ,MODE,II,FREQ')
apdl.append('*VWRITE,II,FRQ')
apdl.append("('  Mode ',F4.0,'   f = ',F10.4,' Hz')")
apdl.append('*ENDDO')
apdl.append('*CFCLOS')
apdl.append('! --- dang dao dong (vec-to rieng chuan hoa theo khoi luong) tai moi tram: MD = so mode')
apdl.append(f'*CFOPEN,{RES_CURVE},txt,,APPEND')
apdl.append(f'*DO,MD,1,{NMODE}')
apdl.append('SET,1,MD')
write_curve_block()
apdl.append('*ENDDO')
apdl.append('*CFCLOS')
apdl.append('! --- chuyen vi UX UY UZ cua moi nut cho tung mode (de ve mode shape 3D), dong k = nut k')
apdl.append('*GET,NMAXN,NODE,0,NUM,MAX')
apdl.append('*DIM,UXA,ARRAY,NMAXN')
apdl.append('*DIM,UYA,ARRAY,NMAXN')
apdl.append('*DIM,UZA,ARRAY,NMAXN')
apdl.append(f'*CFOPEN,{RES_SHAPE},txt')
apdl.append(f'*DO,MD,1,{NMODE}')
apdl.append('SET,1,MD')
apdl.append('*VGET,UXA(1),NODE,1,U,X')
apdl.append('*VGET,UYA(1),NODE,1,U,Y')
apdl.append('*VGET,UZA(1),NODE,1,U,Z')
apdl.append('*VWRITE,UXA(1),UYA(1),UZA(1)')
apdl.append('(3E14.6)')
apdl.append('*ENDDO')
apdl.append('*CFCLOS')
apdl.append('SET,1,1')
apdl.append('/VUP,1,Z')
apdl.append('/VIEW,1,-1,-1,1')
apdl.append('/AUTO,1')
apdl.append('PLDISP,1')
apdl.append('! Xem cac mode khac: SET,1,<mode>  roi  PLNSOL,U,SUM')

apdl_text = '\n'.join(apdl) + '\n'
# so hieu nut mat ngoai (muc 0) va toa do, de ve mode shape 3D tu RES_SHAPE
with open(OML_MAP, 'w') as map_file:
    map_file.write(f'# {NS} tram x {NC} cot: dong = tram j (x), cot = so hieu nut mat ngoai tai cot i\n')
    for j in range(NS):
        map_file.write(' '.join(str(skin_node(j, i, 0)) for i in range(NC)) + '\n')
np.savetxt(OML_MAP.replace('nodes', 'xyz'), np.array(node_xyz), fmt='%.7f',
           header='x y z (m) cua nut 1..N')
written_paths = []
for folder in OUT_DIRS:
    try:
        os.makedirs(folder, exist_ok=True)
        output_path = os.path.join(folder, OUT)
        with open(output_path, 'w', encoding='ascii', errors='replace') as output_file:
            output_file.write(apdl_text)
        written_paths.append(os.path.abspath(output_path))
    except OSError as error:
        print(f'Khong ghi duoc vao {folder}: {error}')


# =============================================================================
# 12. TOM TAT
# =============================================================================
print(f'Cot tren duong bao: {NC}, tram doc boom: {NS}, nut: {len(node_xyz)}, phan tu: {len(elements)}, section: {len(SECS)}')
capped_x = [s['x'] for s in STA if s['capped']]
if capped_x:
    print(f'Gioi han chieu day (TH_FILL = {TH_FILL}) tai {len(capped_x)} tram, x = {min(capped_x)*1000:.0f} .. {max(capped_x)*1000:.0f} mm')
print(f'Jacobian goc nho nhat: {JAC.min():.3e}')
total_mass = 0.0
for element_type in sorted(mass_type):
    print(f'  TYPE {element_type} {TYPE_NAME[element_type]:24s} {n_type[element_type]:7d} pt  {mass_type[element_type]:8.3f} kg')
    total_mass = total_mass + mass_type[element_type]
print(f'  Tong khoi luong boom: {total_mass:.3f} kg')
for path in written_paths:
    print(f'Da ghi {path}')
