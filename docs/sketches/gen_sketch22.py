#!/usr/bin/env python3
# Sketch 22: rotary disc intake valve (owner's sector), continuous rotation 1:1.
import math, sys

BORE, WALL = 46.0, 20.0
STROKE, PIST = 30.0, 40.0
R = 75.0                    # disc radius (arc of exact ring molecules)
CLR = 3.0                   # radial clearance disc -> pocket wall (centre to centre ~5, sealed: gas needs >= 7)
SEPT = 7.0                  # septum bore <-> pocket, 2 rows of Part23
ALPHA = 195.0               # solid sector, deg
BETA = math.degrees(BORE / R)   # port angular width seen from the axis
FULL_CLOSED = ALPHA - BETA
FULL_OPEN = 360.0 - ALPHA - BETA
V_SWEPT = BORE * STROKE
DEAD = BORE * SEPT
POCKET = (360.0 - ALPHA) / 360.0 * math.pi * R * R

out = []
S = 1.6
OX, OY = 420.0, 830.0
def X(x): return OX + S * x
def Y(y): return OY - S * y
def rect(x0, y0, x1, y1, fill, stroke='none', sw=1, extra=''):
    out.append(f'<rect x="{X(min(x0,x1)):.1f}" y="{Y(max(y0,y1)):.1f}" width="{S*abs(x1-x0):.1f}" height="{S*abs(y1-y0):.1f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}" {extra}/>')
def circle(x, y, r, fill, stroke='none', sw=1, extra=''):
    out.append(f'<circle cx="{X(x):.1f}" cy="{Y(y):.1f}" r="{S*r:.1f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}" {extra}/>')
def line(x0, y0, x1, y1, stroke, sw=1, extra=''):
    out.append(f'<line x1="{X(x0):.1f}" y1="{Y(y0):.1f}" x2="{X(x1):.1f}" y2="{Y(y1):.1f}" stroke="{stroke}" stroke-width="{sw}" {extra}/>')
def poly(pts, fill, stroke='none', sw=1, extra=''):
    out.append('<polygon points="' + ' '.join(f'{X(x):.1f},{Y(y):.1f}' for x, y in pts) + f'" fill="{fill}" stroke="{stroke}" stroke-width="{sw}" {extra}/>')
def text(px, py, s, size=12, anchor='start', fill='#222', weight='normal'):
    out.append(f'<text x="{px:.1f}" y="{py:.1f}" font-size="{size}" text-anchor="{anchor}" fill="{fill}" font-weight="{weight}">{s}</text>')
def wtext(x, y, s, size=12, anchor='start', fill='#222', weight='normal'):
    text(X(x), Y(y), s, size, anchor, fill, weight)
def arrow(x0, y0, x1, y1, col, sw=2):
    line(x0, y0, x1, y1, col, sw)
    dx, dy = x1 - x0, y1 - y0; n = math.hypot(dx, dy); ux, uy = dx / n, dy / n
    poly([(x1, y1), (x1 - 4 * ux + 2.2 * uy, y1 - 4 * uy - 2.2 * ux), (x1 - 4 * ux - 2.2 * uy, y1 - 4 * uy + 2.2 * ux)], col)
def gear(cx, cy, r_tip, n, phase=0.0, fill='#d9c27a', stroke='#7a6a2a', depth=6.0, w=5.0):
    pts = []; rf = r_tip - depth
    for i in range(n):
        a = phase + 2 * math.pi * i / n
        for r, da in ((rf, -w / rf - 0.8 / rf), (r_tip, -w / r_tip), (r_tip, w / r_tip), (rf, w / rf + 0.8 / rf)):
            pts.append((cx + r * math.sin(a + da), cy + r * math.cos(a + da)))
    poly(pts, fill, stroke, 1)
def hub(cx, cy):
    circle(cx, cy, 5.5, '#bbb', '#333', 1); circle(cx, cy, 2.6, '#fff', '#333', 1.2)
def pin(x, y):
    circle(x, y, 2.6, '#fff', '#111', 1.3); circle(x, y, 0.9, '#111')
def rod(p, q, w=8.0, head=7.0):
    dx, dy = q[0] - p[0], q[1] - p[1]; n = math.hypot(dx, dy); nx, ny = -dy / n * w / 2, dx / n * w / 2
    poly([(p[0] + nx, p[1] + ny), (q[0] + nx, q[1] + ny), (q[0] - nx, q[1] - ny), (p[0] - nx, p[1] - ny)], 'rgba(40,110,230,0.45)', '#1a4fb0', 1)
    for c in (p, q): circle(c[0], c[1], head, 'rgba(40,110,230,0.45)', '#1a4fb0', 1)
def chain(c1, c2, r, col='#C0392B'):
    dx, dy = c2[0] - c1[0], c2[1] - c1[1]; n = math.hypot(dx, dy); nx, ny = -dy / n * r, dx / n * r
    line(c1[0] + nx, c1[1] + ny, c2[0] + nx, c2[1] + ny, col, 2.4, 'stroke-dasharray="5 3"')
    line(c1[0] - nx, c1[1] - ny, c2[0] - nx, c2[1] - ny, col, 2.4, 'stroke-dasharray="5 3"')
    a0 = math.atan2(ny, nx)
    for c, sgn in ((c1, 1), (c2, -1)):
        pts = [(c[0] + r * math.cos(a0 + sgn * math.pi * k / 36), c[1] + r * math.sin(a0 + sgn * math.pi * k / 36)) for k in range(37)]
        out.append('<path d="M ' + ' L '.join(f'{X(x):.1f} {Y(y):.1f}' for x, y in pts) + f'" fill="none" stroke="{col}" stroke-width="2.4" stroke-dasharray="5 3"/>')
def dashed_gear(cx, cy, r, label=None):
    circle(cx, cy, r, 'none', '#1a4fb0', 1.4, 'stroke-dasharray="4 3"')
    hub(cx, cy)
    if label: wtext(cx + r + 4, cy - 4, label, 10, 'start', '#1a4fb0')

HOUS, CAV, GAS = '#8e8e8e', '#ffffff', '#f3d7ff'

# ---- cylinder, piston at TDC ----
BOT = 60.0
TOP = BOT + 2 + PIST + STROKE + 4          # bore top (head face)
rect(-WALL, BOT - WALL, BORE + WALL, TOP + SEPT, HOUS)
rect(0, BOT, BORE, TOP, CAV)
rect(0.3, TOP - 2 - PIST, BORE - 0.3, TOP - 2, '#f2e34a', '#8a7a10', 1)
pin(BORE / 2, TOP - 2 - PIST + 25)
wtext(BORE / 2, TOP - 2 - PIST + 12, 'поршень в ВМТ', 10, 'middle', '#5a4a10')
wtext(BORE / 2, BOT + 14, 'ход 30', 10, 'middle', '#333')
wtext(-WALL - 5, BOT + 40, 'цилиндр 46', 11, 'end', '#333', 'bold')
# port through the septum (full bore width)
rect(0, TOP, BORE, TOP + SEPT, GAS)
wtext(-WALL - 5, TOP + 4, f'порт = вся ширина, {BORE:.0f} A', 10, 'end', '#7a1a12', 'bold')
wtext(-WALL - 5, TOP - 8, f'перегородка 2 ряда Part23 = {SEPT:.0f} A', 10, 'end', '#7a1a12')
# ---- valve pocket + housing ----
V = (BORE / 2, TOP + SEPT + CLR + R)
rect(V[0] - R - CLR - WALL, TOP + SEPT - 0.5, V[0] + R + CLR + WALL, V[1] + R + CLR + WALL, HOUS)
circle(V[0], V[1], R + CLR, GAS)
# the duct from the pump/receiver into the pocket, right side
DUCT_H = 24.0
rect(V[0] + R + CLR - 2, V[1] - DUCT_H / 2, V[0] + R + CLR + WALL + 30, V[1] + DUCT_H / 2, GAS)
arrow(V[0] + R + CLR + WALL + 26, V[1], V[0] + R + CLR + 6, V[1], '#7a3aa0', 2.5)
wtext(V[0] + R + CLR + WALL + 34, V[1] + 8, 'от насоса,', 11, 'start', '#7a3aa0', 'bold')
wtext(V[0] + R + CLR + WALL + 34, V[1] - 6, 'n = 2..3 n0', 11, 'start', '#7a3aa0')
# the disc: solid sector ALPHA; drawn with the cut-out over the port (open), the solid part up-left
phase = 90.0 + 10.0          # the solid sector's bisector direction, deg from +x (ccw)
a0 = math.radians(phase - ALPHA / 2); a1 = math.radians(phase + ALPHA / 2)
pts = [V]
for k in range(0, 81):
    a = a0 + (a1 - a0) * k / 80
    pts.append((V[0] + R * math.cos(a), V[1] + R * math.sin(a)))
poly(pts, '#f2e34a', '#8a7a10', 1.2)
# exact ring molecules on the arc (dots)
nring = int(round(ALPHA / 360.0 * 2 * math.pi * R / 5.03))
for k in range(nring + 1):
    a = a0 + (a1 - a0) * k / nring
    circle(V[0] + R * math.cos(a), V[1] + R * math.sin(a), 1.6, '#6E9BD0')
hub(*V)
circle(V[0], V[1], 8.7, 'none', '#333', 0.8)
wtext(V[0], V[1] + 30, f'сектор {ALPHA:.0f}°', 12, 'middle', '#5a4a10', 'bold')
wtext(V[0], V[1] + 17, f'r {R:.0f}, Piston23 + обод из колец', 10, 'middle', '#5a4a10')
wtext(V[0], V[1] - 16, 'ступица Rotor13 (шлиц)', 10, 'middle', '#333')
wtext(V[0] - 30, TOP + SEPT + 26, 'вырез над портом: открыт', 10, 'end', '#7a3aa0')
arrow(V[0] + 30, V[1] - R + 14, V[0] + 10, TOP + 2, '#7a3aa0', 2)
# rotation arrow
out.append(f'<path d="M {X(V[0]-R-12):.1f} {Y(V[1]+20):.1f} A {S*(R+12):.1f} {S*(R+12):.1f} 0 0 1 {X(V[0]-20):.1f} {Y(V[1]+R+12):.1f}" fill="none" stroke="#333" stroke-width="1.5"/>')
wtext(V[0] - R - 2, V[1] + R - 6, 'вращение 1:1', 10, 'end', '#333')
wtext(V[0] - 24, V[1] - R / 2, f'карман = ресивер', 10, 'end', '#5a2a7a', 'bold')
wtext(V[0] - 24, V[1] - R / 2 - 12, f'{POCKET:.0f} A² = {POCKET/V_SWEPT:.1f} раб. объёма', 10, 'end', '#5a2a7a')
wtext(V[0] - R + 6, V[1] + R + 3, f'зазор обод-гнездо {CLR:.0f} A (газу нужно >= 7)', 10, 'start', '#333')

# ---- crank, chain, drive shaft, gear train in B ----
c1 = (BORE / 2, -20.0)
gear(c1[0], c1[1], 48, 24, 0.0); hub(*c1)
cp = (c1[0], c1[1] - 15); rod(cp, (BORE / 2, TOP - 2 - PIST + 25)); pin(*cp)
wtext(c1[0], c1[1] - 48 - 12, 'коленвал = звёздочка 24T (A), палец r 15', 10, 'middle', '#5a4a10')
D = (140.0, -20.0)
gear(D[0], D[1], 48, 24, 0.0); hub(*D)
chain(c1, D, 56)
wtext((c1[0] + D[0]) / 2, -20 - 56 - 14, 'цепь R2 1:1, слой A', 11, 'middle', '#C0392B', 'bold')
wtext(D[0], D[1] - 48 - 12, 'привод золотника: звёздочка 24T в A + классика 24T в B', 10, 'middle', '#5a4a10')
# B train: D(24T) -> I1(12T) -> G2(24T) -> I2(12T) -> V(24T): 24-12 seat 75.1
dashed_gear(D[0], D[1], 47.9)
I1 = (D[0], D[1] + 75.1); dashed_gear(I1[0], I1[1], 27.2, 'паразитка 12T (B)')
G2 = (I1[0], I1[1] + 75.1); dashed_gear(G2[0], G2[1], 47.9, '24T (B)')
dvx, dvy = V[0] - G2[0], V[1] - G2[1]; dn = math.hypot(dvx, dvy)
I2 = (G2[0] + dvx / 2, G2[1] + dvy / 2); dashed_gear(I2[0], I2[1], 27.2, 'паразитка 12T (B)')
dashed_gear(V[0], V[1], 47.9)
wtext(V[0] - 24, V[1] - R / 2 - 26, 'в B: 24T на той же ступице (штрих)', 10, 'end', '#1a4fb0')
wtext(G2[0] + 52, G2[1] - 40, 'шестерни слоя B (штрих, под карманом — другой слой):', 10, 'start', '#1a4fb0')
wtext(G2[0] + 52, G2[1] - 52, 'все посадки из динамометра (24T-12T 75.1 A)', 10, 'start', '#1a4fb0')
wtext(G2[0] + 52, G2[1] - 64, f'24T->12T->24T->12T->24T = 1:1; |G2-V| {dn:.0f} = 2 x 75', 10, 'start', '#1a4fb0')
wtext(G2[0] + 52, G2[1] - 76, 'для четырёхтактника: 12T на приводном валу -> 1:2', 10, 'start', '#1a4fb0')

# ---- timing ring ----
TX, TY, TR = 1480.0, 330.0, 120.0
def arc(a0d, a1d, r, col, sw):
    x0, y0 = TX + r * math.sin(math.radians(a0d)), TY - r * math.cos(math.radians(a0d))
    x1, y1 = TX + r * math.sin(math.radians(a1d)), TY - r * math.cos(math.radians(a1d))
    large = 1 if (a1d - a0d) % 360 > 180 else 0
    out.append(f'<path d="M {x0:.1f} {y0:.1f} A {r} {r} 0 {large} 1 {x1:.1f} {y1:.1f}" fill="none" stroke="{col}" stroke-width="{sw}"/>')
lead = 10.0
o0 = -lead; o1 = o0 + BETA; o2 = o1 + FULL_OPEN; o3 = o2 + BETA
arc(o0, o1, TR, '#9fd3a8', 16); arc(o1, o2, TR, '#2a9d3a', 16); arc(o2, o3, TR, '#9fd3a8', 16); arc(o3, o0 + 360, TR, '#999', 16)
for a in range(0, 360, 30):
    text(TX + (TR + 30) * math.sin(math.radians(a)), TY - (TR + 30) * math.cos(math.radians(a)) + 4, str(a), 10, 'middle', '#666')
text(TX, TY - TR - 48, 'Окно впуска по углу коленвала (0 = ВМТ)', 13, 'middle', '#222', 'bold')
text(TX, TY - 6, 'диск 1:1,', 11, 'middle', '#222'); text(TX, TY + 10, f'сектор {ALPHA:.0f}°, порт {BETA:.0f}°', 11, 'middle', '#222')
ly = TY + TR + 58
for col, s in (('#2a9d3a', f'полностью открыт {o1:.0f}..{o2:.0f}° ({FULL_OPEN:.0f}°)'),
               ('#9fd3a8', f'открывается / закрывается по {BETA:.0f}°'),
               ('#999', f'полностью закрыт {o3:.0f}..{o0+360:.0f}° ({FULL_CLOSED:.0f}°)')):
    out.append(f'<rect x="{TX-150}" y="{ly-10}" width="14" height="12" fill="{col}"/>'); text(TX - 130, ly, s, 12); ly += 18
text(TX - 150, ly + 6, f'опережение открытия {lead:.0f}° до ВМТ; сдвиг окна = поворот диска на ступице', 11)

# ---- notes ----
NX, NY = 60.0, 1000.0
V_dead_side = BORE * 30 * 2.556
notes = [
    ('Эскиз 22. Дисковый золотник впуска — ваш сектор с непрерывным вращением', 15, 'bold'),
    (f'Диск r {R:.0f}: сплошной сектор {ALPHA:.0f}°, обод из кольцевых молекул (точная окружность), тело Piston23, ступица Rotor13 — кусок «классики».', 12, 'normal'),
    (f'Гнездо в корпусе Part23 с зазором {CLR:.0f} A: ступеньки решётки ±1.5 A, суммарный зазор 5..6.5 A между центрами — газу нужно >= 7, герметично по всей дуге.', 12, 'normal'),
    (f'Порт — в головке на всю ширину цилиндра ({BORE:.0f} A) через перегородку в 2 ряда ({SEPT:.0f} A): мёртвый объём {DEAD:.0f} A² = {100*DEAD/V_SWEPT:.0f} % рабочего, степень сжатия ~{(V_SWEPT+DEAD)/DEAD:.1f}.', 12, 'normal'),
    (f'   Почему не в боковой стенке: порт 30 σ ({30*2.556:.0f} A) над поршнем в ВМТ даёт {V_dead_side:.0f} A² мёртвого объёма = {V_dead_side/V_SWEPT:.1f} рабочих, степень сжатия ~1.3;', 12, 'normal'),
    ('   перекрыть его поршнем нельзя — порт выше поршня (77 > 40). Ширина порта в головке = 46 A = 18 σ; за окно 5 τ цилиндр берёт 70 % плотности кармана.', 12, 'normal'),
    (f'Карман вокруг диска ({POCKET:.0f} A²) — и есть ресивер: насос качает в него, диск отсекает его от цилиндра на сжатии и рабочем ходе. Отдельный ресивер не нужен.', 12, 'normal'),
    (f'Окно: порт виден с оси под {BETA:.0f}°, поэтому сектор {ALPHA:.0f}° даёт полностью закрыто {FULL_CLOSED:.0f}°, полностью открыто {FULL_OPEN:.0f}°, по {BETA:.0f}° на открытие и закрытие.', 12, 'normal'),
    ('   Меньший диск — шире порт в градусах и длиннее переходы; r = 1.5..2 ширины порта — разумный минимум.', 12, 'normal'),
    ('Привод: цепь R2 в A от коленвала на приводной вал; его ступица несёт звёздочку в A и классику 24T в B; дальше цепочка шестерён в B до 24T на ступице диска (1:1).', 12, 'normal'),
    ('   Все посадки шестерён проверены динамометром. Ступица диска несёт груз в A (диск) и в B (шестерня) — мех-тело с двумя полезными нагрузками, как мы и предполагали.', 12, 'normal'),
    ('   Для четырёхтактного цикла поставить на приводной вал 12T вместо 24T — диск пойдёт 1:2. Для пробы в редакторе хватит скоростного привода на ступицу диска.', 12, 'normal'),
    ('Нагрузка: давление кармана на грань сектора ~60/A x 75 A ≈ 4500, момент ~1.7e5 на ступице — держит привод, ступицы такое держали с запасом. Трения нет, прижим к седлу бесплатный.', 12, 'normal'),
    ('Проверить при постройке: обкатка диска в гнезде за оборот (мин. расстояние обод-гнездо и грани-порт), герметичность закрытого порта (счёт газа в цилиндре за 500 апд), момент на ступице.', 12, 'bold'),
]
y = NY
for s, size, w in notes:
    text(NX, y, s, size, 'start', '#222', w); y += size + 5

W, H = 1900, 1330
svg = f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="Segoe UI, Arial, sans-serif"><rect width="{W}" height="{H}" fill="#fff"/>' + '\n'.join(out) + '</svg>'
open(sys.argv[1], 'w', encoding='utf-8').write(svg)
print('ok', 'beta %.1f closed %.1f open %.1f pocket %.0f dead %.0f' % (BETA, FULL_CLOSED, FULL_OPEN, POCKET, DEAD))
