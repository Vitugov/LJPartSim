#!/usr/bin/env python3
# Sketch 21: feeding the cylinder — two pump variants for the 2D x 2 world.
import math, sys

SIG = 2.556            # gas sigma
HOLE = 30 * SIG        # the owner's inlet hole, 30 sigma = 76.7 A
V_CYL = 46 * 30        # swept volume of the engine cylinder, A^2
V_GAS = 20.0           # thermal speed of the cooled gas, A/tau
T_WIN = 5.0            # intake window, tau (~500 updates)
def tau_fill(V, W): return math.pi * V / (V_GAS * W)

out = []
S = 1.5
def X(x, ox): return ox + S * x
def Y(y, oy): return oy - S * y
def rect(ox, oy, x0, y0, x1, y1, fill, stroke='none', sw=1, extra=''):
    out.append(f'<rect x="{X(min(x0,x1),ox):.1f}" y="{Y(max(y0,y1),oy):.1f}" width="{S*abs(x1-x0):.1f}" height="{S*abs(y1-y0):.1f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}" {extra}/>')
def circle(ox, oy, x, y, r, fill, stroke='none', sw=1, extra=''):
    out.append(f'<circle cx="{X(x,ox):.1f}" cy="{Y(y,oy):.1f}" r="{S*r:.1f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}" {extra}/>')
def line(ox, oy, x0, y0, x1, y1, stroke, sw=1, extra=''):
    out.append(f'<line x1="{X(x0,ox):.1f}" y1="{Y(y0,oy):.1f}" x2="{X(x1,ox):.1f}" y2="{Y(y1,oy):.1f}" stroke="{stroke}" stroke-width="{sw}" {extra}/>')
def poly(ox, oy, pts, fill, stroke='none', sw=1, extra=''):
    out.append('<polygon points="' + ' '.join(f'{X(x,ox):.1f},{Y(y,oy):.1f}' for x, y in pts) + f'" fill="{fill}" stroke="{stroke}" stroke-width="{sw}" {extra}/>')
def text(px, py, s, size=12, anchor='start', fill='#222', weight='normal'):
    out.append(f'<text x="{px:.1f}" y="{py:.1f}" font-size="{size}" text-anchor="{anchor}" fill="{fill}" font-weight="{weight}">{s}</text>')
def wtext(ox, oy, x, y, s, size=12, anchor='start', fill='#222', weight='normal'):
    text(X(x, ox), Y(y, oy), s, size, anchor, fill, weight)
def arrow(ox, oy, x0, y0, x1, y1, col, sw=2):
    line(ox, oy, x0, y0, x1, y1, col, sw)
    dx, dy = x1 - x0, y1 - y0; n = math.hypot(dx, dy); ux, uy = dx / n, dy / n
    poly(ox, oy, [(x1, y1), (x1 - 4 * ux + 2.2 * uy, y1 - 4 * uy - 2.2 * ux), (x1 - 4 * ux - 2.2 * uy, y1 - 4 * uy + 2.2 * ux)], col)
def gear(ox, oy, cx, cy, r_tip, n, phase=0.0, fill='#d9c27a', stroke='#7a6a2a', depth=6.0, w=5.0):
    pts = []; rf = r_tip - depth
    for i in range(n):
        a = phase + 2 * math.pi * i / n
        for r, da in ((rf, -w / rf - 0.8 / rf), (r_tip, -w / r_tip), (r_tip, w / r_tip), (rf, w / rf + 0.8 / rf)):
            pts.append((cx + r * math.sin(a + da), cy + r * math.cos(a + da)))
    poly(ox, oy, pts, fill, stroke, 1)
def hub(ox, oy, cx, cy):
    circle(ox, oy, cx, cy, 5.5, '#bbb', '#333', 1); circle(ox, oy, cx, cy, 2.6, '#fff', '#333', 1.2)
def pin(ox, oy, x, y):
    circle(ox, oy, x, y, 2.6, '#fff', '#111', 1.3); circle(ox, oy, x, y, 0.9, '#111')
def rod(ox, oy, p, q, w=8.0, head=7.0):
    dx, dy = q[0] - p[0], q[1] - p[1]; n = math.hypot(dx, dy); nx, ny = -dy / n * w / 2, dx / n * w / 2
    poly(ox, oy, [(p[0] + nx, p[1] + ny), (q[0] + nx, q[1] + ny), (q[0] - nx, q[1] - ny), (p[0] - nx, p[1] - ny)], 'rgba(40,110,230,0.45)', '#1a4fb0', 1)
    for c in (p, q): circle(ox, oy, c[0], c[1], head, 'rgba(40,110,230,0.45)', '#1a4fb0', 1)
def chain(ox, oy, c1, c2, r, col='#C0392B'):
    dx, dy = c2[0] - c1[0], c2[1] - c1[1]; n = math.hypot(dx, dy); nx, ny = -dy / n * r, dx / n * r
    line(ox, oy, c1[0] + nx, c1[1] + ny, c2[0] + nx, c2[1] + ny, col, 2.4, 'stroke-dasharray="5 3"')
    line(ox, oy, c1[0] - nx, c1[1] - ny, c2[0] - nx, c2[1] - ny, col, 2.4, 'stroke-dasharray="5 3"')
    a0 = math.atan2(ny, nx)
    for c, sgn in ((c1, 1), (c2, -1)):
        pts = [(c[0] + r * math.cos(a0 + sgn * math.pi * k / 36), c[1] + r * math.sin(a0 + sgn * math.pi * k / 36)) for k in range(37)]
        d = 'M ' + ' L '.join(f'{X(x,ox):.1f} {Y(y,oy):.1f}' for x, y in pts)
        out.append(f'<path d="{d}" fill="none" stroke="{col}" stroke-width="2.4" stroke-dasharray="5 3"/>')

HOUS, CAV, GAS = '#8e8e8e', '#ffffff', '#f3d7ff'
BORE, WALL = 46.0, 20.0
STROKE, PIST = 30.0, 40.0

def engine(ox, oy):
    """Engine cylinder: bore 46 (x 0..46), bottom face y 60, piston at BDC, head above the hole."""
    hole_y0 = 60 + 2 + PIST + STROKE + 4
    top = hole_y0 + HOLE + 4
    rect(ox, oy, -WALL, 40, BORE + WALL, top + WALL, HOUS)
    rect(ox, oy, 0, 60, BORE, top, CAV)
    rect(ox, oy, 0.3, 62, BORE - 0.3, 62 + PIST, '#f2e34a', '#8a7a10', 1)
    pin(ox, oy, BORE / 2, 62 + 25)
    rect(ox, oy, BORE, hole_y0, BORE + WALL, hole_y0 + HOLE, CAV)                                   # the hole
    rect(ox, oy, BORE + 4, hole_y0, BORE + 12, hole_y0 + HOLE, '#e8433a', '#7a1a12', 1, 'fill-opacity="0.55"')   # the owner's shutter
    wtext(ox, oy, BORE / 2, top + 7, 'головка', 10, 'middle', '#333')
    wtext(ox, oy, BORE / 2, 62 + 23, 'поршень', 10, 'middle', '#5a4a10')
    wtext(ox, oy, BORE / 2, 62 + 11, '11 x 8', 10, 'middle', '#5a4a10')
    wtext(ox, oy, -WALL - 5, 120, 'цилиндр 46', 11, 'end', '#333', 'bold')
    wtext(ox, oy, -WALL - 5, 107, 'ход 30', 10, 'end', '#333')
    wtext(ox, oy, -WALL - 5, hole_y0 + HOLE / 2 + 4, 'дыра 30 σ', 11, 'end', '#7a1a12', 'bold')
    wtext(ox, oy, -WALL - 5, hole_y0 + HOLE / 2 - 9, f'= {HOLE:.0f} A, затвор ваш', 10, 'end', '#7a1a12')
    line(ox, oy, -WALL - 2, hole_y0 + HOLE / 2, BORE + 2, hole_y0 + HOLE / 2, '#7a1a12', 0.8, 'stroke-dasharray="3 3"')
    return hole_y0, top

def receiver(ox, oy, hole_y0, y1, label=True):
    rx0 = BORE + WALL
    REC_W = 40.0
    rect(ox, oy, rx0, hole_y0 - WALL, rx0 + REC_W + WALL, y1 + WALL, HOUS)
    rect(ox, oy, rx0, hole_y0, rx0 + REC_W, y1, GAS)
    if label:
        wtext(ox, oy, rx0 + REC_W / 2, (hole_y0 + y1) / 2 + 12, 'ресивер', 12, 'middle', '#5a2a7a', 'bold')
        wtext(ox, oy, rx0 + REC_W / 2, (hole_y0 + y1) / 2 - 2, f'{REC_W:.0f} x {y1-hole_y0:.0f}', 10, 'middle', '#5a2a7a')
        wtext(ox, oy, rx0 + REC_W / 2, (hole_y0 + y1) / 2 - 14, f'= {REC_W*(y1-hole_y0):.0f} A²', 10, 'middle', '#5a2a7a')
        wtext(ox, oy, rx0 + REC_W / 2, (hole_y0 + y1) / 2 - 27, 'n = 2..3 n0', 10, 'middle', '#5a2a7a')
    return rx0, REC_W

def crank(ox, oy, c, throw, pin_target, label):
    gear(ox, oy, c[0], c[1], 48, 24, 0.0); hub(ox, oy, *c)
    cp = (c[0], c[1] - throw)
    rod(ox, oy, cp, pin_target); pin(ox, oy, *cp)
    wtext(ox, oy, c[0], c[1] - 48 - 12, label, 10, 'middle', '#5a4a10')
    return cp

# =====================================================================================
# Panel A: piston pump on a second shaft, chain 1:1 from the crank sprocket
# =====================================================================================
ox, oy = 150.0, 880.0
hole_y0, top = engine(ox, oy)
REC_Y1 = top + 28                                   # receiver reaches up to the tank's bottom wall
rx0, REC_W = receiver(ox, oy, hole_y0, REC_Y1)
# pump cylinder to the right of the receiver; chamber top = REC_Y1 (delivery passage there)
PB, PSTROKE, PPIST = 72.6, 40.0, 40.0
px0 = rx0 + REC_W + WALL + 6
pump_top = REC_Y1
pump_y0 = pump_top - (PSTROKE + PPIST + 6)
rect(ox, oy, px0 - 6, pump_y0 - WALL, px0 + PB + WALL, pump_top + WALL, HOUS)
rect(ox, oy, px0, pump_y0, px0 + PB, pump_top, CAV)
rect(ox, oy, px0 + 0.3, pump_y0 + 2, px0 + PB - 0.3, pump_y0 + 2 + PPIST, '#f2e34a', '#8a7a10', 1)
ppin = (px0 + PB / 2, pump_y0 + 2 + 25)
pin(ox, oy, *ppin)
wtext(ox, oy, px0 + PB / 2, pump_y0 + 2 + 23, 'поршень насоса 17 x 8', 10, 'middle', '#5a4a10')
wtext(ox, oy, px0 + PB / 2, pump_y0 + 2 + 11, f'бор {PB:.0f} (26 кол.), ход {PSTROKE:.0f}', 10, 'middle', '#5a4a10')
rect(ox, oy, px0, pump_y0 + 2 + PPIST, px0 + PB, pump_top, GAS)
wtext(ox, oy, px0 + PB / 2, pump_y0 + 2 + PPIST + 14, 'НМТ: камера полна', 10, 'middle', '#5a2a7a')
# delivery passage into the receiver (20 A tall, under the pump's head)
rect(ox, oy, rx0 + REC_W, pump_top - 20, px0, pump_top, GAS)
arrow(ox, oy, px0 - 1, pump_top - 10, rx0 + REC_W + 2, pump_top - 10, '#7a3aa0')
wtext(ox, oy, (rx0 + REC_W + px0) / 2, pump_top - 32, 'подача 20 A', 10, 'middle', '#7a3aa0')
# mouth to the tank through the head wall: the whole bore minus 8 A each side; flap on a pin at the left edge
mouth_x0, mouth_x1 = px0 + 8, px0 + PB - 8
rect(ox, oy, mouth_x0, pump_top, mouth_x1, pump_top + WALL, GAS)
line(ox, oy, mouth_x0, pump_top + 1, mouth_x1 - 3, pump_top + 15, '#1a7a3a', 4.5)
pin(ox, oy, mouth_x0, pump_top + 1)
# tank above the receiver and the pump
tank_y0 = pump_top + WALL
tank_x0, tank_x1 = rx0, px0 + PB + WALL + 10
rect(ox, oy, tank_x0 - WALL, tank_y0 - 1, tank_x1 + WALL, tank_y0 + 80 + WALL, HOUS)
rect(ox, oy, tank_x0, tank_y0, tank_x1, tank_y0 + 80, GAS)
wtext(ox, oy, (tank_x0 + tank_x1) / 2, tank_y0 + 50, 'бак со смесью, n0', 13, 'middle', '#5a2a7a', 'bold')
wtext(ox, oy, (mouth_x0 + mouth_x1) / 2, tank_y0 + 30, f'устье {mouth_x1-mouth_x0:.0f} A — вся ширина камеры, не порт', 10, 'middle', '#5a2a7a')
wtext(ox, oy, (mouth_x0 + mouth_x1) / 2, tank_y0 + 17, 'лепесток 2 кол. x 56 A на оси Pin1 (зелёный), открыт на всасывании', 10, 'middle', '#1a7a3a')
# cranks + chain
c1 = (BORE / 2, -8.0); c2 = (px0 + PB / 2, -8.0)
crank(ox, oy, c1, 15, (BORE / 2, 62 + 25), 'коленвал = звёздочка 24T, палец r 15')
crank(ox, oy, c2, 20, ppin, 'вал насоса = звёздочка 24T, палец r 20')
chain(ox, oy, c1, c2, 56)
wtext(ox, oy, (c1[0] + c2[0]) / 2, -8 - 56 - 14, 'цепь R2, 1:1, слой A; фаза: ВМТ насоса = открытие затвора', 11, 'middle', '#C0392B', 'bold')
wtext(ox, oy, (c1[0] + c2[0]) / 2, -8 + 48 + 22, 'оба шатуна в слое B, полосы не пересекаются', 10, 'middle', '#1a4fb0')
text(X(-WALL, ox), Y(tank_y0 + 80 + WALL, oy) - 36, 'A. Поршневой насос на втором валу через цепь', 17, 'start', '#222', 'bold')
text(X(-WALL, ox), Y(tank_y0 + 80 + WALL, oy) - 16, f'вытеснение {PB*PSTROKE:.0f} A² за цикл = {PB*PSTROKE/V_CYL:.1f} объёма цилиндра; ресивер {REC_W*(REC_Y1-hole_y0):.0f} A²', 12, 'start', '#222')

# =====================================================================================
# Panel B: Roots blower
# =====================================================================================
ox2, oy2 = 1120.0, 880.0
hole_y0, top = engine(ox2, oy2)
rx0, REC_W = receiver(ox2, oy2, hole_y0, REC_Y1)
RT, RH = 40.0, 14.0
r1 = (rx0 + REC_W + WALL + RT + 6, hole_y0 + 30.0)
r2 = (r1[0], r1[1] + 54.0)
hx0, hx1 = r1[0] - RT - WALL - 4, r1[0] + RT + WALL + 4
rect(ox2, oy2, hx0, r1[1] - RT - WALL - 4, hx1, r2[1] + RT + 4 + WALL, HOUS)
for c in (r1, r2): circle(ox2, oy2, c[0], c[1], RT + 2.5, GAS)
def lobe(c, phase, col='#d9c27a'):
    pts = []
    for k in range(120):
        a = 2 * math.pi * k / 120
        r = RH + (RT - RH) * (0.5 + 0.5 * math.cos(2 * (a - phase))) ** 2.2
        pts.append((c[0] + r * math.cos(a), c[1] + r * math.sin(a)))
    poly(ox2, oy2, pts, col, '#7a6a2a', 1)
lobe(r1, 0.0); lobe(r2, math.pi / 2)
for c in (r1, r2):
    hub(ox2, oy2, *c)
    circle(ox2, oy2, c[0], c[1], 27.2, 'none', '#1a4fb0', 1.3, 'stroke-dasharray="4 3"')
# inlet (top of the housing, into the tank), outlet (left, into the receiver)
rect(ox2, oy2, r2[0] - 30, r2[1] + RT + 2, r2[0] + 30, r2[1] + RT + 4 + WALL, GAS)
out_y = (r1[1] + r2[1]) / 2
rect(ox2, oy2, rx0 + REC_W, out_y - 12, r1[0] - RT - 2, out_y + 12, GAS)
arrow(ox2, oy2, r1[0] - RT - 3, out_y, rx0 + REC_W + 2, out_y, '#7a3aa0')
wtext(ox2, oy2, (rx0 + REC_W + r1[0] - RT) / 2, out_y - 20, 'выход 24 A', 10, 'middle', '#7a3aa0')
arrow(ox2, oy2, r2[0] + RT - 7, r2[1] + 22, r2[0] + RT - 7, r2[1] - 22, '#7a3aa0')
wtext(ox2, oy2, r2[0] + RT + 6, r2[1] - 2, 'карман ~900 A²', 10, 'start', '#7a3aa0')
wtext(ox2, oy2, r2[0] + RT + 6, r2[1] - 14, 'зазор к корпусу 2..3 A', 10, 'start', '#7a3aa0')
wtext(ox2, oy2, r1[0] + RT + 6, r1[1] + 6, 'роторы: тело из решётки', 10, 'start', '#5a4a10')
wtext(ox2, oy2, r1[0] + RT + 6, r1[1] - 6, 'Piston23, r 40, 2 лопасти, 90°', 10, 'start', '#5a4a10')
wtext(ox2, oy2, r1[0] + RT + 6, r1[1] - 20, 'штрих: классика 12T в слое B', 10, 'start', '#1a4fb0')
wtext(ox2, oy2, r1[0] + RT + 6, r1[1] - 32, 'на тех же ступицах (A+B)', 10, 'start', '#1a4fb0')
# tank above
tank_y0 = r2[1] + RT + 4 + WALL
tank_x0, tank_x1 = rx0, hx1 + 10
rect(ox2, oy2, tank_x0 - WALL, tank_y0 - 1, tank_x1 + WALL, tank_y0 + 60 + WALL, HOUS)
rect(ox2, oy2, tank_x0, tank_y0, tank_x1, tank_y0 + 60, GAS)
wtext(ox2, oy2, (tank_x0 + tank_x1) / 2, tank_y0 + 36, 'бак со смесью, n0', 13, 'middle', '#5a2a7a', 'bold')
wtext(ox2, oy2, r2[0], tank_y0 + 14, 'вход 60 A, лопасть сама закрывает', 10, 'middle', '#7a3aa0')
# receiver top wall closes against the housing — fine (drawn overlapping grey)
# drive: crank sprocket -> chain -> intermediate hub under the housing (sprocket A + 12T in B) -> idler -> r1 gear
c1b = (BORE / 2, -8.0)
crank(ox2, oy2, c1b, 15, (BORE / 2, 62 + 25), 'коленвал = звёздочка 24T')
ci = (r1[0], -8.0)
gear(ox2, oy2, ci[0], ci[1], 48, 24, 0.0); hub(ox2, oy2, *ci)
circle(ox2, oy2, ci[0], ci[1], 27.2, 'none', '#1a4fb0', 1.3, 'stroke-dasharray="4 3"')
chain(ox2, oy2, c1b, ci, 56)
# idler gear(s) in B between the intermediate shaft and r1 (dashed circles)
mid_y = (ci[1] + 27.2 + r1[1] - 27.2) / 2
n_idlers = 2
gap = (r1[1] - 27.2) - (ci[1] + 27.2)
idler_r = gap / (2 * n_idlers)
for k in range(n_idlers):
    cy = ci[1] + 27.2 + idler_r * (2 * k + 1)
    circle(ox2, oy2, ci[0], cy, idler_r, 'none', '#1a4fb0', 1.3, 'stroke-dasharray="4 3"')
    hub(ox2, oy2, ci[0], cy)
wtext(ox2, oy2, ci[0] + 50, ci[1] + 4, 'промвал: звёздочка 24T в A,', 10, 'start', '#1a4fb0')
wtext(ox2, oy2, ci[0] + 50, ci[1] - 8, 'классика 12T в B (A+B ступица)', 10, 'start', '#1a4fb0')
wtext(ox2, oy2, ci[0] + idler_r + 6, ci[1] + 27.2 + idler_r, f'паразитки в B, r {idler_r:.0f}', 10, 'start', '#1a4fb0')
wtext(ox2, oy2, (c1b[0] + ci[0]) / 2, -8 - 56 - 14, 'цепь R2, 1:1, слой A', 11, 'middle', '#C0392B', 'bold')
text(X(-WALL, ox2), Y(tank_y0 + 60 + WALL, oy2) - 36, 'B. Нагнетатель Рутса', 17, 'start', '#222', 'bold')
text(X(-WALL, ox2), Y(tank_y0 + 60 + WALL, oy2) - 16, 'роторы r 40 в A, 2 лопасти; 4 кармана/об ≈ 3600 A² = 2.6 объёма цилиндра при 1:1', 12, 'start', '#222')

# =====================================================================================
# Notes
# =====================================================================================
NX, NY = 60.0, 1035.0
notes = [
    ('Исходное: дыра 30 σ (77 A) в правой стенке цилиндра, затвор ваш; нужна плотность n перед ней к моменту открытия.', 13, 'bold'),
    (f'Эффузия: поток n·v·W/π, наполнение по экспоненте с τ = πV/(vW). Цилиндр {V_CYL:.0f} A², v ≈ {V_GAS:.0f} A/τ (остывший газ), окно {T_WIN:.0f} τ ≈ 500 апд:', 12, 'normal'),
    (f'   через 15 A: τ {tau_fill(V_CYL,15):.0f} τ → {100*(1-math.exp(-T_WIN/tau_fill(V_CYL,15))):.0f} % плотности ресивера;  через вашу дыру {HOLE:.0f} A: τ {tau_fill(V_CYL,HOLE):.1f} τ → {100*(1-math.exp(-T_WIN/tau_fill(V_CYL,HOLE))):.0f} %. Дыра хорошая: цилиндр берёт почти всё, что есть в ресивере.', 12, 'normal'),
    ('   Значит, задача насоса — успеть за остальные ~500 апд поднять n в ресивере до 2..3 n0. Потолок: газ σ 2.56 упирается в 0.14/A² (дальше жидкость), бак 0.05..0.08 → x2..x3.', 12, 'normal'),
    ('Правило для любого насоса: ВСАСЫВАНИЕ не через порт — та же эффузия съест такт. Устье во всю ширину камеры прямо в бак; закрывает его лепесток (A) или сама лопасть (B).', 12, 'normal'),
    ('   Нагнетание в ресивер — узким каналом: там газ ВЫТЕСНЯЕТСЯ поршнем/лопастью, а не диффундирует.', 12, 'normal'),
    ('', 5, 'normal'),
    ('A. Все детали проверены: посадка 2:3 (поршень 17 кол. в 26 свободных), шатун в B, цепь R2 1:1, звёздочки 24T с пальцем. Новое — лепесток: брусок Piston23 2 кол. x 56 A', 12, 'normal'),
    ('   на оси Pin1/Bearing6, закрывается перепадом: ΔP·L ≈ 60/A x 56 ≈ 3400 на массу 22 x 12 = 264 → 1 A за ~0.3 τ (30 апд), цикл 1000 — успевает. Седло — кромка устья.', 12, 'normal'),
    ('   Вытеснение 2900 A² = 2.1 цилиндра за цикл при ресивере 4000 A² → установившееся n ≈ 2 n0 (с учётом утечки через лепесток — проверить). Фаза задаётся цепью.', 12, 'normal'),
    ('B. Рутс: подача ровная и без клапанов, устье 60 A. Новое — лопастной ротор из решётки (зазор 2..3 A к корпусу держит газ: проходу нужно ≥ 7 A между центрами стенок),', 12, 'normal'),
    ('   корпус по профилю «восьмёрки», синхронизация двух роторов классическими 12T в слое B на тех же ступицах (мех-тело с полезной нагрузкой в A и в B), промвал A+B,', 12, 'normal'),
    ('   две паразитки в B до ротора. Вдвое больше новых деталей, чем в A, и лопасть под нагрузкой — непроверенная конструкция.', 12, 'normal'),
    ('Мой порядок: сначала A; B — если захочется ровной подачи или будет тесно по месту. Шестерённый насос из настоящих шестерён отпал: впадина зуба держит 1 молекулу газа.', 12, 'bold'),
]
y = NY
for s, size, w in notes:
    text(NX, y, s, size, 'start', '#222', w); y += size + 5

W, H = 1900, 1300
svg = f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="Segoe UI, Arial, sans-serif"><rect width="{W}" height="{H}" fill="#fff"/>' + '\n'.join(out) + '</svg>'
open(sys.argv[1], 'w', encoding='utf-8').write(svg)
print('ok')
