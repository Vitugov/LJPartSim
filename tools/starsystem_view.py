"""Viewer for the dumps of `SimTests.exe starsystem` (LMOL v3).

    py tools/starsystem_view.py <prefix> <i,j,k|all> [--sheet out.png] [--half R]
                                [--cols N] [--tile px] [--quiet] [--track]

For every listed dump index it prints one summary line and the table of
condensed clumps (connected dense cells), and optionally renders the frames
into one contact-sheet PNG (no third-party imaging library is needed).

Clump columns: n = molecules, r = distance of the clump centre from the
centre of mass of the whole system, vt = tangential speed about that centre,
vc = circular speed the enclosed mass would require at r (law p, G from the
run header if given with --g/--p), T = thermal energy per molecule inside the
clump after removing its bulk motion and rigid rotation, size = rms radius.
"""
import struct, sys, zlib, glob, os
import numpy as np

DOMAIN = 75.0
MASS = 18.0


def load(path):
    with open(path, 'rb') as f:
        data = f.read()
    magic, version, dc = struct.unpack_from('<iii', data, 0)
    assert magic == 0x4C4F4D4C and version == 3, 'need LMOL v3'
    off = 12
    pos_all, vel_all, eint_all = [], [], []
    for _ in range(dc):
        ox, oy, count = struct.unpack_from('<iiI', data, off)
        off += 12
        if count:
            pos = np.frombuffer(data, '<f4', count * 2, off).reshape(-1, 2); off += count * 8
            vel = np.frombuffer(data, '<f4', count * 2, off).reshape(-1, 2); off += count * 8
            off += count * 2      # type
            off += count * 4      # orientation
            off += count * 4      # angular velocity
            off += count * 1      # lambda
            off += count * 2      # tracked
            eint = np.frombuffer(data, '<u4', count, off); off += count * 4
            pos_all.append(pos.astype(np.float64) + np.array([ox * DOMAIN, oy * DOMAIN]))
            vel_all.append(vel.astype(np.float64))
            eint_all.append(eint)
    if not pos_all:
        return np.zeros((0, 2)), np.zeros((0, 2)), np.zeros(0, np.uint32)
    return np.concatenate(pos_all), np.concatenate(vel_all), np.concatenate(eint_all)


def clumps(pos, cell=6.0, dense=2, min_n=12):
    """Connected components of cells holding >= `dense` molecules."""
    if len(pos) == 0:
        return np.zeros(0, int), 0
    origin = pos.min(axis=0)
    ij = np.floor((pos - origin) / cell).astype(np.int64)
    w = int(ij[:, 0].max()) + 1
    key = ij[:, 1] * w + ij[:, 0]
    uniq, inv, counts = np.unique(key, return_inverse=True, return_counts=True)
    is_dense = counts >= dense
    dense_keys = uniq[is_dense]
    index = {int(k): n for n, k in enumerate(dense_keys)}
    parent = list(range(len(dense_keys)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for k, n in index.items():
        for dk in (1, w - 1, w, w + 1):
            m = index.get(k + dk)
            if m is not None:
                ra, rb = find(n), find(m)
                if ra != rb:
                    parent[ra] = rb
    roots = np.array([find(n) for n in range(len(dense_keys))], dtype=np.int64)
    cell_label = np.full(len(uniq), -1, dtype=np.int64)
    cell_label[is_dense] = roots
    lab = cell_label[inv]
    # relabel by size, drop small ones
    out = np.full(len(pos), -1, dtype=np.int64)
    ids, sizes = np.unique(lab[lab >= 0], return_counts=True)
    order = np.argsort(-sizes)
    k = 0
    for o in order:
        if sizes[o] < min_n:
            break
        out[lab == ids[o]] = k
        k += 1
    return out, k


def analyse(pos, vel, g=None, p=2, max_rows=14, quiet=False):
    n = len(pos)
    if n == 0:
        print('   (empty)')
        return None
    com = pos.mean(axis=0)
    vcom = vel.mean(axis=0)
    r = pos - com
    v = vel - vcom
    lab, k = clumps(pos)
    in_clump = lab >= 0
    ke = 0.5 * MASS * (v ** 2).sum(axis=1)
    rows = []
    for c in range(k):
        sel = lab == c
        nc = int(sel.sum())
        pc = pos[sel].mean(axis=0)
        vc = vel[sel].mean(axis=0) - vcom
        rel = pos[sel] - pc
        dv = vel[sel] - vel[sel].mean(axis=0)
        inertia = (rel ** 2).sum()
        omega = (rel[:, 0] * dv[:, 1] - rel[:, 1] * dv[:, 0]).sum() / max(inertia, 1e-9)
        dv_th = dv - omega * np.stack([-rel[:, 1], rel[:, 0]], axis=1)
        temp = 0.5 * MASS * (dv_th ** 2).sum() / nc
        d = pc - com
        dist = float(np.hypot(*d))
        vt = float((d[0] * vc[1] - d[1] * vc[0]) / max(dist, 1e-9))
        vr = float((d[0] * vc[0] + d[1] * vc[1]) / max(dist, 1e-9))
        rows.append((nc, dist, vt, vr, temp, float(np.sqrt(inertia / nc)), pc))
    star_n = rows[0][0] if rows else 0
    star_pos = rows[0][6] if rows else com
    print('   N=%d  condensed=%.1f%%  clumps(>=12)=%d  biggest=%d (%.1f%%)  KE/N=%.1f  gasT=%.1f'
          % (n, 100.0 * in_clump.mean(), k, star_n, 100.0 * star_n / n, ke.mean(),
             ke[~in_clump].mean() if (~in_clump).any() else 0.0))
    if not quiet:
        # Orbit of every clump about the biggest one (two-body estimate, law
        # p = 2 only): rp / ra = peri- and apocentre, "unb" = not bound.
        star_vel = vel[lab == 0].mean(axis=0) if k else vcom
        star_size = rows[0][5] if rows else 0.0
        print('     #      n   r_star   v_tan   v_rad  v_circ      rp      ra       T   size   (star rms radius %.0f)' % star_size)
        for i, (nc, dist, vt, vr, temp, size, pc) in enumerate(rows[:max_rows]):
            d = pc - star_pos
            ds = float(np.hypot(*d))
            if i == 0 or ds < 1:
                print('   %3d %6d %8.0f %7s %7s %7s %7s %7s %7.1f %6.1f' % (i, nc, 0, '', '', '', '', '', temp, size))
                continue
            vrel = vel[lab == i].mean(axis=0) - star_vel
            vtan = float((d[0] * vrel[1] - d[1] * vrel[0]) / ds)
            vrad = float((d[0] * vrel[0] + d[1] * vrel[1]) / ds)
            vcirc = rp = ra = float('nan')
            if g is not None and p == 2:
                mu = g * (star_n + nc) * MASS
                vcirc = (mu / ds) ** 0.5
                en = 0.5 * float(vrel @ vrel) - mu / ds
                h = ds * vtan
                if en < 0:
                    a = -mu / (2 * en)
                    ecc = max(0.0, 1 + 2 * en * h * h / mu ** 2) ** 0.5
                    rp, ra = a * (1 - ecc), a * (1 + ecc)
            orb = ('%7.0f %7.0f' % (rp, ra)) if rp == rp else '    unb     unb'
            print('   %3d %6d %8.0f %7.2f %7.2f %7.2f %s %7.1f %6.1f' % (i, nc, ds, vtan, vrad, vcirc, orb, temp, size))
        if len(rows) > max_rows:
            print('     ... %d more' % (len(rows) - max_rows))
    return lab, com, star_pos


def track_line(pos, vel, min_n=30):
    """One line per dump: the star and every other clump as n@distance(T)."""
    lab, k = clumps(pos, min_n=min_n)
    if k == 0:
        return 'no clumps'
    out = []
    star = pos[lab == 0].mean(axis=0)
    for c in range(k):
        sel = lab == c
        rel = pos[sel] - pos[sel].mean(axis=0)
        dv = vel[sel] - vel[sel].mean(axis=0)
        inertia = (rel ** 2).sum()
        omega = (rel[:, 0] * dv[:, 1] - rel[:, 1] * dv[:, 0]).sum() / max(inertia, 1e-9)
        dv = dv - omega * np.stack([-rel[:, 1], rel[:, 0]], axis=1)
        temp = 0.5 * MASS * (dv ** 2).sum() / sel.sum()
        if c == 0:
            out.append('star %d (%.1f%%, T %.0f, R %.0f)' % (sel.sum(), 100.0 * sel.sum() / len(pos), temp,
                                                           (2 * inertia / sel.sum()) ** 0.5))
        else:
            out.append('%d@%.0f(T%.0f)' % (sel.sum(), np.hypot(*(pos[sel].mean(axis=0) - star)), temp))
    return '  '.join(out)


def write_png(path, rgb):
    h, w, _ = rgb.shape
    raw = b''.join(b'\x00' + rgb[y].tobytes() for y in range(h))

    def chunk(tag, payload):
        c = struct.pack('>I', len(payload)) + tag + payload
        return c + struct.pack('>I', zlib.crc32(tag + payload) & 0xffffffff)

    with open(path, 'wb') as f:
        f.write(b'\x89PNG\r\n\x1a\n')
        f.write(chunk(b'IHDR', struct.pack('>IIBBBBB', w, h, 8, 2, 0, 0, 0)))
        f.write(chunk(b'IDAT', zlib.compress(raw, 6)))
        f.write(chunk(b'IEND', b''))


def render(pos, vel, lab, centre, half, tile):
    img = np.zeros((tile, tile, 3), dtype=np.float64)
    if len(pos) == 0:
        return img.astype(np.uint8)
    scale = tile / (2.0 * half)
    px = ((pos[:, 0] - centre[0] + half) * scale).astype(np.int64)
    py = ((centre[1] + half - pos[:, 1]) * scale).astype(np.int64)
    ok = (px >= 0) & (px < tile) & (py >= 0) & (py < tile)
    px, py, lb = px[ok], py[ok], lab[ok]
    dens = np.zeros((tile, tile))
    np.add.at(dens, (py, px), 1.0)
    cond = np.zeros((tile, tile))
    np.add.at(cond, (py[lb >= 0], px[lb >= 0]), 1.0)
    star = np.zeros((tile, tile))
    np.add.at(star, (py[lb == 0], px[lb == 0]), 1.0)
    full = max(1.0, 10.9 ** -1 / scale ** 2 * 1.0)      # molecules per pixel at condensed density
    lum = np.clip(np.log1p(dens * 6.0 / full) / np.log1p(6.0), 0, 1)
    lum = np.where(dens > 0, np.maximum(lum, 0.35), 0.0)
    frac_c = np.divide(cond, dens, out=np.zeros_like(dens), where=dens > 0)
    frac_s = np.divide(star, dens, out=np.zeros_like(dens), where=dens > 0)
    gas = np.array([0.45, 0.65, 1.0])
    clump = np.array([0.4, 1.0, 0.5])
    sun = np.array([1.0, 0.8, 0.3])
    col = (gas[None, None, :] * (1 - frac_c)[..., None]
           + clump[None, None, :] * (frac_c - frac_s)[..., None]
           + sun[None, None, :] * frac_s[..., None])
    img = col * lum[..., None] * 255.0
    return np.clip(img, 0, 255).astype(np.uint8)


def main():
    args = sys.argv[1:]
    if len(args) < 2:
        print(__doc__)
        return 1
    prefix, which = args[0], args[1]
    opt = {'--sheet': None, '--half': None, '--cols': 3, '--tile': 420, '--g': None, '--p': 2}
    quiet = '--quiet' in args
    for k in list(opt):
        if k in args:
            opt[k] = args[args.index(k) + 1]
    if which == 'all':
        base = os.path.basename(prefix)
        idx = sorted(int(os.path.basename(p)[len(base) + 1:-4])
                     for p in glob.glob(prefix + '_*.bin')
                     if os.path.basename(p).startswith(base + '_')
                     and os.path.basename(p)[len(base) + 1:-4].isdigit())
    else:
        idx = [int(x) for x in which.split(',')]
    g = float(opt['--g']) if opt['--g'] else None
    p = int(opt['--p'])
    tile = int(opt['--tile'])
    cols = int(opt['--cols'])
    tiles = []
    for i in idx:
        path = '%s_%03d.bin' % (prefix, i)
        if not os.path.exists(path):
            continue
        pos, vel, _ = load(path)
        if '--track' in args:
            print('[%03d] %s' % (i, track_line(pos, vel)))
            continue
        print('[%03d]' % i)
        res = analyse(pos, vel, g, p, quiet=quiet)
        if opt['--sheet'] and res is not None:
            lab, com, star_pos = res
            half = float(opt['--half']) if opt['--half'] else 1125.0
            tiles.append(render(pos, vel, lab, com, half, tile))
    if opt['--sheet'] and tiles:
        rows = (len(tiles) + cols - 1) // cols
        sheet = np.zeros((rows * (tile + 4), cols * (tile + 4), 3), dtype=np.uint8) + 40
        for n, t in enumerate(tiles):
            y, x = (n // cols) * (tile + 4), (n % cols) * (tile + 4)
            sheet[y:y + tile, x:x + tile] = t
        write_png(opt['--sheet'], sheet)
        print('sheet:', opt['--sheet'])
    return 0


if __name__ == '__main__':
    sys.exit(main())
