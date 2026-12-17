#!/usr/bin/env python3
# Sketch 20: double-acting steam engine with a piston valve driven by an eccentric on a
# second gear (1:1 mesh with the crank gear). Vertical layout (lattice slides vertically).
import math, sys

# ---------------- geometry (A), y up, crank axis at the origin ----------------
RP, RA, RF, NT = 45.0, 49.0, 35.0, 13            # gears: pitch/tip/root radius, teeth
CD = 2 * RP                                       # centre distance
G2 = (CD * math.cos(math.radians(-30)), CD * math.sin(math.radians(-30)))   # gear 2 centre
R_CRANK, E_VALVE = 15.0, 22.0                     # crank throw, eccentric throw
L_ROD = 146.0                                     # conrod pin-to-pin (30 rows of S23)
BORE = 46.0                                       # bore, free width (17 housing columns)
WALL = 20.0                                       # 7 housing columns / rows
PISTON_W, PISTON_H = 45.7, 40.0                   # 11 x 8 S23, pin 25 above the bottom
PIN_UP = 25.0
Y_TDC = R_CRANK + L_ROD                           # piston pin at TDC
Y_BDC = L_ROD - R_CRANK
PORT_H = 17.0                                     # 5 rows
PB_Y0 = Y_BDC - PIN_UP - 2.5 - 3.0 - PORT_H       # bottom port: just under the piston at BDC
PB_Y1 = PB_Y0 + PORT_H
BOT_FACE = PB_Y0 - 3.0
PT_Y0 = Y_TDC + (PISTON_H - PIN_UP) + 2.5 + 3.0   # top port: just above the piston at TDC
PT_Y1 = PT_Y0 + PORT_H
HEAD_FACE = PT_Y1 + 3.0
V_MID = 0.5 * (PT_Y0 + PT_Y1 + PB_Y0 + PB_Y1) / 2.0 * 2.0 / 2.0  # midline of the two ports
V_MID = 0.5 * ((PT_Y0 + PT_Y1) / 2.0 + (PB_Y0 + PB_Y1) / 2.0)
D_HEAD = (PT_Y0 + PT_Y1) / 2.0 - V_MID            # head offset from the midline
HEAD_H = 30.0                                     # 6 rows of S23
LAP = (HEAD_H - PORT_H) / 2.0
VCH_W = 40.7                                      # valve channel free width (14 columns)
VCH_X = 85.0                                      # valve channel centre (offset 7 from gear 2)
VCH_X0, VCH_X1 = VCH_X - VCH_W / 2, VCH_X + VCH_W / 2
VCH_Y0 = V_MID - D_HEAD - HEAD_H / 2 - E_VALVE - 4.0
VCH_Y1 = V_MID + D_HEAD + HEAD_H / 2 + E_VALVE + 4.0
HEAD_W = 39.3                                     # 9 columns of S23
SPINE_W = 8.8                                     # 2 columns
TANK_X0 = VCH_X1 + WALL + 3.0
TANK_W, TANK_H = 190.0, 250.0
TANK_Y0 = VCH_Y0 + 2.0 + PORT_H + WALL + 6.0
INLET_H = 20.0
EXB_Y0 = VCH_Y0 + 2.0                             # bottom exhaust passage (to the right, under the tank)
EXB_Y1 = EXB_Y0 + PORT_H
ALPHA = math.degrees(math.acos(LAP / E_VALVE))
DELTA = ALPHA - 10.0                              # admission opens 10 deg before TDC
X_LEFT = -BORE / 2 - WALL - 3.0
TANK_BREAK_X, TANK_BREAK_Y = TANK_X0 + 120.0, TANK_Y0 + 150.0   # drawn truncated

def u_valve(phi_deg):
    return E_VALVE * math.cos(math.radians(phi_deg - DELTA))

# ---------------- svg helpers ----------------
S = 2.0
OX, OY = 300.0, 800.0
def X(x): return OX + S * x
def Y(y): return OY - S * y
out = []
def rect(x0, y0, x1, y1, fill, stroke='none', sw=1, extra=''):
    out.append(f'<rect x="{X(min(x0,x1)):.1f}" y="{Y(max(y0,y1)):.1f}" width="{S*abs(x1-x0):.1f}" height="{S*abs(y1-y0):.1f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}" {extra}/>')
def circle(x, y, r, fill, stroke='none', sw=1, extra=''):
    out.append(f'<circle cx="{X(x):.1f}" cy="{Y(y):.1f}" r="{S*r:.1f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}" {extra}/>')
def line(x0, y0, x1, y1, stroke, sw=1, extra=''):
    out.append(f'<line x1="{X(x0):.1f}" y1="{Y(y0):.1f}" x2="{X(x1):.1f}" y2="{Y(y1):.1f}" stroke="{stroke}" stroke-width="{sw}" {extra}/>')
def poly(pts, fill, stroke='none', sw=1, extra=''):
    out.append('<polygon points="' + ' '.join(f'{X(x):.1f},{Y(y):.1f}' for x, y in pts) + f'" fill="{fill}" stroke="{stroke}" stroke-width="{sw}" {extra}/>')
def text(px, py, s, size=13, anchor='start', fill='#222', weight='normal', extra=''):
    out.append(f'<text x="{px:.1f}" y="{py:.1f}" font-size="{size}" text-anchor="{anchor}" fill="{fill}" font-weight="{weight}" {extra}>{s}</text>')
def wtext(x, y, s, size=13, anchor='start', fill='#222', weight='normal'):
    text(X(x), Y(y), s, size, anchor, fill, weight)
def dim(x0, y0, x1, y1, label, off=0, side=1):
    # dimension line with ticks and a label at the middle
    line(x0, y0, x1, y1, '#1a5fb4', 1)
    dx, dy = x1 - x0, y1 - y0
    n = math.hypot(dx, dy); nx, ny = -dy / n, dx / n
    for (x, y) in ((x0, y0), (x1, y1)):
        line(x - nx * 2, y - ny * 2, x + nx * 2, y + ny * 2, '#1a5fb4', 1)
    mx, my = (x0 + x1) / 2 + nx * off, (y0 + y1) / 2 + ny * off
    text(X(mx), Y(my) + (4 if side > 0 else 0), label, 11, 'middle', '#1a5fb4')

def gear_pts(cx, cy, phase_deg):
    pts = []
    for i in range(NT):
        a = math.radians(phase_deg) + 2 * math.pi * i / NT
        for r, da in ((RF, -4.7 / RF - 1.0 / RF), (RA, -4.7 / RA), (RA, 4.7 / RA), (RF, 4.7 / RF + 1.0 / RF)):
            pts.append((cx + r * math.sin(a + da), cy + r * math.cos(a + da)))
    return pts

# ---------------- housing ----------------
HOUS = '#8e8e8e'
CAV = '#ffffff'
# cylinder block
rect(X_LEFT, BOT_FACE - WALL, VCH_X0 - WALL, HEAD_FACE + WALL + 3, HOUS)
# valve block (channel open at the top)
rect(VCH_X0 - WALL, VCH_Y0 - WALL, VCH_X1 + WALL, VCH_Y1, HOUS)
# tank block (truncated)
rect(VCH_X1, VCH_Y0 - WALL, TANK_BREAK_X, TANK_BREAK_Y, HOUS)
# cavities
rect(-BORE / 2, BOT_FACE, BORE / 2, HEAD_FACE, CAV)                                  # bore
rect(VCH_X0, VCH_Y0, VCH_X1, VCH_Y1 + 2, CAV)                                        # valve channel
rect(BORE / 2, PT_Y0, VCH_X0, PT_Y1, CAV)                                            # top port
rect(BORE / 2, PB_Y0, VCH_X0, PB_Y1, CAV)                                            # bottom port
rect(VCH_X1, V_MID - INLET_H / 2, TANK_X0, V_MID + INLET_H / 2, '#f3d7ff')           # tank inlet
rect(TANK_X0, TANK_Y0, TANK_BREAK_X + 1, TANK_BREAK_Y + 1, '#f3d7ff')                # tank (gas)
rect(VCH_X1, EXB_Y0, TANK_BREAK_X + 1, EXB_Y1, CAV)                                  # bottom exhaust passage
# break marks on the truncated tank
for k in range(0, 8):
    y = TANK_Y0 - 30 + k * ((TANK_BREAK_Y - TANK_Y0 + 32) / 8)
    line(TANK_BREAK_X - 3, y, TANK_BREAK_X + 3, y + 5, '#444', 1.2)
for k in range(0, 8):
    x = TANK_X0 - 22 + k * ((TANK_BREAK_X - TANK_X0 + 24) / 8)
    line(x, TANK_BREAK_Y - 3, x + 5, TANK_BREAK_Y + 3, '#444', 1.2)

# ---------------- gears (layer A) ----------------
GEAR = '#d9c27a'
PHI = 60.0                                                  # crank 60 deg after TDC
poly(gear_pts(0, 0, PHI), GEAR, '#7a6a2a', 1)
# gear 2: a gap faces gear 1 at the line of centres
ang_to_g1 = math.degrees(math.atan2(-G2[0], -G2[1]))        # from gear 2 towards gear 1, 0 = up, + = cw
poly(gear_pts(G2[0], G2[1], ang_to_g1 + 180.0 / NT), GEAR, '#7a6a2a', 1)
circle(0, 0, RP, 'none', '#7a6a2a', 0.6, 'stroke-dasharray="4 3"')
circle(G2[0], G2[1], RP, 'none', '#7a6a2a', 0.6, 'stroke-dasharray="4 3"')
# lightening windows on the crank side of gear 1 (balance)
for a in (-55, 55):
    ar = math.radians(a)
    circle(26 * math.sin(ar), 26 * math.cos(ar), 5.5, CAV, '#7a6a2a', 0.8)
# axes
for (cx, cy) in ((0, 0), G2):
    circle(cx, cy, 6.5, '#bbb', '#333', 1)       # Bearing6 ring
    circle(cx, cy, 3.2, '#fff', '#333', 1.2)     # Pin1 axis, anchored X|Y
    line(cx - 2, cy, cx + 2, cy, '#333', 1); line(cx, cy - 2, cx, cy + 2, '#333', 1)

# crank pin and eccentric pin
crank = (R_CRANK * math.sin(math.radians(PHI)), R_CRANK * math.cos(math.radians(PHI)))
th_e = -PHI + DELTA                                             # eccentric angle, 0 = up, + = cw
ecc = (G2[0] + E_VALVE * math.sin(math.radians(th_e)), G2[1] + E_VALVE * math.cos(math.radians(th_e)))
circle(0, 0, R_CRANK, 'none', '#555', 0.6, 'stroke-dasharray="3 3"')
circle(G2[0], G2[1], E_VALVE, 'none', '#555', 0.6, 'stroke-dasharray="3 3"')

# ---------------- piston and valve (layer A) ----------------
yp = R_CRANK * math.cos(math.radians(PHI)) + math.sqrt(L_ROD ** 2 - (R_CRANK * math.sin(math.radians(PHI))) ** 2)
px0, px1 = -PISTON_W / 2, PISTON_W / 2
pb, pt = yp - PIN_UP - 2.5, yp - PIN_UP - 2.5 + PISTON_H
# piston with a stepped skirt arch (11 cols: outer 2 cols full, col 3 minus 2 rows, inner 5 minus 3 rows)
cw = PISTON_W / 11
pts = [(px0, pt), (px1, pt), (px1, pb), (px1 - 2 * cw, pb), (px1 - 2 * cw, pb + 10), (px1 - 3 * cw, pb + 10),
       (px1 - 3 * cw, pb + 15), (px0 + 3 * cw, pb + 15), (px0 + 3 * cw, pb + 10), (px0 + 2 * cw, pb + 10), (px0 + 2 * cw, pb)]
poly(pts, '#f2e34a', '#8a7a10', 1)
pin_p = (0.0, yp)

u = u_valve(PHI)
for sgn in (+1, -1):
    yc = V_MID + sgn * D_HEAD + u
    rect(VCH_X - HEAD_W / 2, yc - HEAD_H / 2, VCH_X + HEAD_W / 2, yc + HEAD_H / 2, '#e8433a', '#7a1a12', 1)
rect(VCH_X - SPINE_W / 2, V_MID - D_HEAD + u, VCH_X + SPINE_W / 2, V_MID + D_HEAD + u, '#e8433a', '#7a1a12', 1)
pin_v = (VCH_X, V_MID - D_HEAD + u)

# ---------------- rods (layer B, translucent) ----------------
def rod(p, q, head_r=8.0, w=9.0):
    dx, dy = q[0] - p[0], q[1] - p[1]; n = math.hypot(dx, dy); nx, ny = -dy / n * w / 2, dx / n * w / 2
    poly([(p[0] + nx, p[1] + ny), (q[0] + nx, q[1] + ny), (q[0] - nx, q[1] - ny), (p[0] - nx, p[1] - ny)], 'rgba(40,110,230,0.45)', '#1a4fb0', 1)
    for c in (p, q):
        circle(c[0], c[1], head_r, 'rgba(40,110,230,0.45)', '#1a4fb0', 1)
rod(crank, pin_p)
rod(ecc, pin_v)
# twin pins
for c in (crank, pin_p, ecc, pin_v):
    circle(c[0], c[1], 3.0, '#fff', '#111', 1.4)
    circle(c[0], c[1], 1.0, '#111')

# ---------------- exhaust arrows, gas ----------------
def arrow(x0, y0, x1, y1, col='#b0004a'):
    line(x0, y0, x1, y1, col, 2)
    dx, dy = x1 - x0, y1 - y0; n = math.hypot(dx, dy); ux, uy = dx / n, dy / n
    poly([(x1, y1), (x1 - 4 * ux + 2.2 * uy, y1 - 4 * uy - 2.2 * ux), (x1 - 4 * ux - 2.2 * uy, y1 - 4 * uy + 2.2 * ux)], col)
arrow(VCH_X, VCH_Y1 + 4, VCH_X, VCH_Y1 + 22)
arrow(TANK_BREAK_X - 20, (EXB_Y0 + EXB_Y1) / 2, TANK_BREAK_X + 8, (EXB_Y0 + EXB_Y1) / 2)
arrow(TANK_X0 + 14, V_MID, VCH_X1 + 2, V_MID, '#7a3aa0')

# ---------------- labels (world coords) ----------------
wtext(VCH_X, VCH_Y1 + 27, 'выхлоп верхней полости', 11, 'middle', '#b0004a')
wtext(TANK_BREAK_X + 10, EXB_Y0 - 8, 'выхлоп нижней', 11, 'end', '#b0004a')
wtext(TANK_X0 + 95, TANK_Y0 + 120, f'бак {TANK_W:.0f} x {TANK_H:.0f} A', 13, 'middle', '#5a2a7a', 'bold')
wtext(TANK_X0 + 95, TANK_Y0 + 104, '(обрезан на рисунке)', 11, 'middle', '#5a2a7a')
wtext(TANK_X0 + 18, V_MID + 14, f'впуск {INLET_H:.0f} A', 11, 'start', '#7a3aa0')
wtext(0, HEAD_FACE + 9, 'головка', 11, 'middle', '#333')
wtext(0, pt - 9, 'поршень 11x8', 10, 'middle', '#5a4a10')
wtext(X_LEFT - 40, (PB_Y0 + PB_Y1) / 2 + 40, 'цилиндр', 12, 'end', '#333', 'bold')
wtext(X_LEFT - 40, (PB_Y0 + PB_Y1) / 2 + 26, f'{BORE:.0f} A свободно', 11, 'end', '#333')
wtext(X_LEFT - 40, (PB_Y0 + PB_Y1) / 2 + 13, '(17 кол.), ход 30', 11, 'end', '#333')
wtext(BORE / 2 + 2, PT_Y1 + 3, f'окно {PORT_H:.0f} A (5 рядов)', 10, 'start', '#333')
wtext(BORE / 2 + 2, PB_Y0 - 9, f'окно {PORT_H:.0f} A (5 рядов)', 10, 'start', '#333')
wtext(VCH_X1 + WALL + 8, 22, 'золотник', 12, 'start', '#7a1a12', 'bold')
wtext(VCH_X1 + WALL + 8, 9, f'канал {VCH_W:.0f} A (14 кол.)', 11, 'start', '#7a1a12')
wtext(VCH_X1 + WALL + 8, -4, f'бурты 9x6 S23, ход +-{E_VALVE:.0f}', 11, 'start', '#7a1a12')
wtext(VCH_X1 + WALL + 8, -17, f'перекрыша {LAP:.1f} A', 11, 'start', '#7a1a12')
wtext(-RA - 4, 0, 'шестерня 1', 12, 'end', '#5a4a10', 'bold')
wtext(-RA - 4, -13, f'{NT} зубьев, r {RP:.0f}', 11, 'end', '#5a4a10')
wtext(-RA - 4, -26, f'кривошип r {R_CRANK:.0f}', 11, 'end', '#5a4a10')
wtext(-RA - 4, -39, 'маховик, окна = балансир', 11, 'end', '#5a4a10')
wtext(G2[0] + RA + 4, G2[1] - 30, 'шестерня 2', 12, 'start', '#5a4a10', 'bold')
wtext(G2[0] + RA + 4, G2[1] - 43, f'{NT} зубьев, r {RP:.0f}, 1:1', 11, 'start', '#5a4a10')
wtext(G2[0] + RA + 4, G2[1] - 56, f'эксцентрик r {E_VALVE:.0f}', 11, 'start', '#5a4a10')
wtext(G2[0] + RA + 4, G2[1] - 69, f'фаза {DELTA:.0f} deg при ВМТ', 11, 'start', '#5a4a10')
wtext(crank[0] + 10, crank[1] - 4, 'палец кривошипа', 10, 'start', '#1a4fb0')
wtext(ecc[0] + 8, ecc[1] + 6, 'эксцентрик', 10, 'start', '#1a4fb0')
wtext(pin_p[0] + 6, pin_p[1] - 10, 'палец поршня', 10, 'start', '#1a4fb0')
wtext(pin_v[0] + 22, pin_v[1] - 12, 'палец золотника', 10, 'start', '#1a4fb0')
wtext(-BORE / 2 + 1, BOT_FACE + 26, 'шатун', 10, 'start', '#1a4fb0', 'bold')
wtext(-BORE / 2 + 1, BOT_FACE + 16, f'L {L_ROD:.0f}', 9, 'start', '#1a4fb0')
wtext(-BORE / 2 + 1, BOT_FACE + 6, '30 рядов, B', 9, 'start', '#1a4fb0')
wtext(VCH_X0 + 4, VCH_Y0 - 6, 'тяга золотника', 11, 'start', '#1a4fb0', 'bold')
wtext(VCH_X0 + 4, VCH_Y0 - 18, 'слой B, L ~110', 10, 'start', '#1a4fb0')
# dimensions
dim(-BORE / 2, HEAD_FACE + WALL + 14, BORE / 2, HEAD_FACE + WALL + 14, f'{BORE:.0f} (17 кол.)', 0, 1)
dim(VCH_X0, VCH_Y1 + 36, VCH_X1, VCH_Y1 + 36, f'{VCH_W:.0f} (14 кол.)', 0, 1)
dim(0, 0, G2[0], G2[1], f'{CD:.0f}', 6, 1)
dim(X_LEFT - 12, BOT_FACE, X_LEFT - 12, HEAD_FACE, f'{HEAD_FACE - BOT_FACE:.0f}', -6, 1)
dim(VCH_X1 + WALL + 12, VCH_Y0, VCH_X1 + WALL + 12, VCH_Y1, f'{VCH_Y1 - VCH_Y0:.0f}', 0, 1)
dim(X_LEFT, HEAD_FACE + WALL + 14, X_LEFT + WALL, HEAD_FACE + WALL + 14, '20 (7)', 0, 1)
dim(BORE / 2, HEAD_FACE + WALL + 14, VCH_X0, HEAD_FACE + WALL + 14, f'{VCH_X0 - BORE / 2:.0f} (14 кол.)', 0, 1)
dim(X_LEFT - 30, BOT_FACE, X_LEFT - 30, 0, f'{BOT_FACE:.0f}', -6, 1)

# ---------------- timing diagram ----------------
TX, TY, TR = 1470.0, 300.0, 115.0
def arc(a0, a1, r, col, sw):
    # crank angle: 0 = TDC (up), + = clockwise
    x0, y0 = TX + r * math.sin(math.radians(a0)), TY - r * math.cos(math.radians(a0))
    x1, y1 = TX + r * math.sin(math.radians(a1)), TY - r * math.cos(math.radians(a1))
    large = 1 if (a1 - a0) % 360 > 180 else 0
    out.append(f'<path d="M {x0:.1f} {y0:.1f} A {r} {r} 0 {large} 1 {x1:.1f} {y1:.1f}" fill="none" stroke="{col}" stroke-width="{sw}"/>')
adm0, adm1 = DELTA - ALPHA, DELTA + ALPHA
ex0, ex1 = DELTA + 90.0, DELTA + 270.0
out.append(f'<circle cx="{TX}" cy="{TY}" r="{TR + 34}" fill="none" stroke="#ddd"/>')
out.append(f'<circle cx="{TX}" cy="{TY}" r="{TR - 34}" fill="none" stroke="#ddd"/>')
for a in range(0, 360, 30):
    x, y = TX + (TR + 40) * math.sin(math.radians(a)), TY - (TR + 40) * math.cos(math.radians(a))
    text(x, y + 4, str(a), 10, 'middle', '#666')
# top chamber (outer ring), bottom chamber (inner ring, shifted 180)
for (r, sh, name) in ((TR + 14, 0, 'верх'), (TR - 14, 180, 'низ')):
    arc(adm0 + sh, adm1 + sh, r, '#2a9d3a', 12)
    arc(adm1 + sh, ex0 + sh, r, '#9fd3a8', 12)
    arc(ex0 + sh, ex1 + sh, r, '#d9342b', 12)
    arc(ex1 + sh, adm0 + sh + 360, r, '#999', 12)
text(TX, TY - TR - 58, 'Фазы по углу кривошипа (0 = ВМТ, по часовой)', 13, 'middle', '#222', 'bold')
text(TX, TY + 6, 'внешнее кольцо — верх', 11, 'middle', '#222')
text(TX, TY + 20, 'внутреннее — низ', 11, 'middle', '#222')
ly = TY + TR + 62
for (col, s) in (('#2a9d3a', f'впуск {adm0:.0f}..{adm1:.0f}'), ('#9fd3a8', f'расширение {adm1:.0f}..{ex0:.0f}'),
                 ('#d9342b', f'выхлоп {ex0:.0f}..{ex1:.0f}'), ('#999', f'сжатие {ex1:.0f}..{adm0 + 360:.0f}')):
    out.append(f'<rect x="{TX - 150}" y="{ly - 10}" width="14" height="12" fill="{col}"/>')
    text(TX - 130, ly, s, 12)
    ly += 18

# ---------------- notes ----------------
NX, NY = 920.0, 540.0
notes = [
    ('Эскиз 20. Цилиндр двойного действия + золотник на второй шестерне', 15, 'bold'),
    ('Как на видео, но повёрнуто на 90°: в нашей решётке скользить можно только по вертикали,', 12, 'normal'),
    ('поэтому цилиндр и канал золотника вертикальны, а «одна над другой» стало «рядом».', 12, 'normal'),
    ('', 8, 'normal'),
    ('Слой A (Part23 корпус, Piston23 всё подвижное): корпус с баком, поршень 11x8 с юбкой,', 12, 'normal'),
    ('золотник (два бурта 9x6 + хребет 2 кол.), шестерня 1 = маховик с кривошипом, шестерня 2 с эксцентриком.', 12, 'normal'),
    ('Слой B (синее): только шатун и тяга золотника. Они не пересекаются: шатун в полосе x = -23..23,', 12, 'normal'),
    ('тяга в полосе x = 48..115. Шатун проходит «сквозь» глухое дно цилиндра — оно в слое A.', 12, 'normal'),
    ('Оси: Pin1 в Bearing6, якорь X|Y, полезная нагрузка только в A. Четыре сдвоенных пальца (A+B):', 12, 'normal'),
    ('кривошип, поршень, эксцентрик, золотник. Гвозди корпуса: PinSpline23, как в Steam-3.', 12, 'normal'),
    ('', 8, 'normal'),
    ('Зацепление: 13 зубьев на обеих, шаг 21.7 A, зуб 2 колонки (9.4 A с контактом), зазор 2.3 A,', 12, 'normal'),
    ('высота зуба 14 A (3 ряда), перекрытие по радиусу 8 A. Шестерня 2 крутится в обратную сторону,', 12, 'normal'),
    (f'поэтому эксцентрик ставится под {DELTA:.0f}° по часовой от вертикали при ВМТ и идёт к вертикали.', 12, 'normal'),
    ('', 8, 'normal'),
    ('Золотник: впуск между буртами из бака (посередине), выхлоп — за буртами, наружу: верх канала', 12, 'normal'),
    ('открыт, низ — через канал под баком вправо. Низ канала глухой: тяга в слое B проходит сквозь него.', 12, 'normal'),
    (f'Перекрыша {LAP:.1f} при ходе {E_VALVE:.0f}: открытие окна до {E_VALVE - LAP:.1f} A (свободно ~{E_VALVE - LAP - 7:.0f}), отсечка {adm1:.0f}°.', 12, 'normal'),
    ('Хочешь раньше отсечку — выше бурты (перекрыша 9 -> отсечка 116°), но окно открывается меньше.', 12, 'normal'),
    ('', 8, 'normal'),
    ('Мёртвый объём: окна стоят за ходом поршня, по 20 A с каждого конца (~70% рабочего).', 12, 'normal'),
    ('Это цена простых окон в общей стенке (как на видео). Убрать — подвести окна через головку и дно.', 12, 'normal'),
    (f'Расход: ~3000 A² бака на ход, 6000 на оборот; бак {TANK_W:.0f}x{TANK_H:.0f} = {TANK_W * TANK_H:.0f} A² ~ 8 оборотов до половины давления.', 12, 'normal'),
    ('', 8, 'normal'),
    ('Проверить скриптом до постройки: обкатка зубьев (мин. расстояние S23-S23 >= 4.6 за оборот),', 12, 'normal'),
    ('поршень/золотник против корпуса в крайних точках, шатун против тяги в B за оборот,', 12, 'normal'),
    ('вершины зубьев против дна цилиндра и дна канала (зазор >= 4.2 + 4), все окна >= 10 A свободно.', 12, 'normal'),
]
y = NY
for (s, size, w) in notes:
    text(NX, y, s, size, 'start', '#222', w)
    y += size + 5

# ---------------- legend ----------------
LX, LY = 920.0, 60.0
text(LX, LY, 'Легенда', 13, 'start', '#222', 'bold')
items = [('#8e8e8e', 'корпус Part23 (A)'), ('#f2e34a', 'поршень Piston23 (A)'), ('#e8433a', 'золотник Piston23 (A)'),
         ('#d9c27a', 'шестерни Piston23 (A)'), ('rgba(40,110,230,0.45)', 'шатун и тяга (B)'), ('#f3d7ff', 'газ в баке')]
y = LY + 18
for col, s in items:
    out.append(f'<rect x="{LX}" y="{y - 10}" width="16" height="12" fill="{col}" stroke="#555" stroke-width="0.5"/>')
    text(LX + 24, y, s, 12)
    y += 18
text(LX, y + 4, 'Размеры в ангстремах. Механизм показан при', 11); text(LX, y + 20, 'кривошипе 60° после ВМТ: верх — впуск, низ — выхлоп.', 11)

W, H = 1700, 1080
svg = f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="Segoe UI, Arial, sans-serif"><rect width="{W}" height="{H}" fill="#fff"/>' + '\n'.join(out) + '</svg>'
path = sys.argv[1]
open(path, 'w', encoding='utf-8').write(svg)
print('ok', path)
print(f'Y_TDC {Y_TDC} Y_BDC {Y_BDC} ports top {PT_Y0:.1f}..{PT_Y1:.1f} bottom {PB_Y0:.1f}..{PB_Y1:.1f} faces {BOT_FACE:.1f}/{HEAD_FACE:.1f}')
print(f'valve mid {V_MID:.1f} d {D_HEAD:.1f} channel {VCH_Y0:.1f}..{VCH_Y1:.1f} lap {LAP} alpha {ALPHA:.1f} delta {DELTA:.1f} adm {adm0:.1f}..{adm1:.1f} exh {ex0:.1f}..{ex1:.1f}')
print(f'gear2 {G2[0]:.1f},{G2[1]:.1f} tank {TANK_X0:.1f}.. y {TANK_Y0:.1f}')
