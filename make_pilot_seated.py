import math
import struct

SEG = 28
RING = 18


def uv_sphere(rx, ry, rz, cx=0.0, cy=0.0, cz=0.0, seg=SEG, ring=RING, zmin=-1.0, zmax=1.0):
    tris = []
    for i in range(ring):
        t0 = math.pi * i / ring
        t1 = math.pi * (i + 1) / ring
        for j in range(seg):
            p0 = 2 * math.pi * j / seg
            p1 = 2 * math.pi * (j + 1) / seg

            def pt(t, p):
                z = math.cos(t)
                if z < zmin or z > zmax:
                    return None
                r = math.sin(t)
                return (cx + rx * r * math.cos(p), cy + ry * r * math.sin(p), cz + rz * z)

            a = pt(t0, p0)
            b = pt(t0, p1)
            c = pt(t1, p1)
            d = pt(t1, p0)
            if a and b and c:
                tris.append((a, b, c))
            if a and c and d:
                tris.append((a, c, d))
    return tris


def _map_axis(x, y, z, axis):
    if axis == "x":
        return z, y, x
    if axis == "y":
        return x, z, y
    return x, y, z


def cylinder(r, h, cx=0.0, cy=0.0, cz=0.0, seg=SEG, r_top=None, cap_top=True, cap_bottom=True, axis="z"):
    if r_top is None:
        r_top = r
    tris = []
    zb, zt = -h / 2, h / 2
    for j in range(seg):
        a0 = 2 * math.pi * j / seg
        a1 = 2 * math.pi * (j + 1) / seg

        def pt(rr, zz):
            x, y, z = _map_axis(rr * math.cos(a0), rr * math.sin(a0), 0, axis)
            return x, y, z

        b = _map_axis(r * math.cos(a0), r * math.sin(a0), zb, axis)
        c = _map_axis(r * math.cos(a1), r * math.sin(a1), zb, axis)
        d = _map_axis(r_top * math.cos(a0), r_top * math.sin(a0), zt, axis)
        e = _map_axis(r_top * math.cos(a1), r_top * math.sin(a1), zt, axis)
        b = (cx + b[0], cy + b[1], cz + b[2])
        c = (cx + c[0], cy + c[1], cz + c[2])
        d = (cx + d[0], cy + d[1], cz + d[2])
        e = (cx + e[0], cy + e[1], cz + e[2])
        if axis == "z":
            cb, ct = (cx, cy, cz + zb), (cx, cy, cz + zt)
        elif axis == "y":
            cb, ct = (cx, cy + zb, cz), (cx, cy + zt, cz)
        else:
            cb, ct = (cx + zb, cy, cz), (cx + zt, cy, cz)
        tris.append((b, d, c))
        tris.append((c, d, e))
        if cap_bottom:
            tris.append((cb, c, b))
        if cap_top:
            tris.append((ct, d, e))
    return tris


def torus(R, r, cx=0.0, cy=0.0, cz=0.0, seg=SEG, tube=10, axis="z"):
    tris = []
    for i in range(seg):
        u0 = 2 * math.pi * i / seg
        u1 = 2 * math.pi * (i + 1) / seg
        for j in range(tube):
            v0 = 2 * math.pi * j / tube
            v1 = 2 * math.pi * (j + 1) / tube

            def pt(u, v):
                x, y, z = _map_axis((R + r * math.cos(v)) * math.cos(u),
                                    (R + r * math.cos(v)) * math.sin(u),
                                    r * math.sin(v), axis)
                return cx + x, cy + y, cz + z

            a, b, c, d = pt(u0, v0), pt(u0, v1), pt(u1, v1), pt(u1, v0)
            tris.append((a, b, c))
            tris.append((a, c, d))
    return tris


def box(sx, sy, sz, cx=0.0, cy=0.0, cz=0.0):
    x0, x1 = cx - sx / 2, cx + sx / 2
    y0, y1 = cy - sy / 2, cy + sy / 2
    z0, z1 = cz - sz / 2, cz + sz / 2
    v = [(x0, y0, z0), (x1, y0, z0), (x1, y1, z0), (x0, y1, z0),
         (x0, y0, z1), (x1, y0, z1), (x1, y1, z1), (x0, y1, z1)]
    faces = [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4),
             (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)]
    tris = []
    for f in faces:
        a, b, c, d = (v[i] for i in f)
        tris.append((a, b, c))
        tris.append((a, c, d))
    return tris


def rod(p1, p2, r, seg=12):
    x1, y1, z1 = p1
    x2, y2, z2 = p2
    dx, dy, dz = x2 - x1, y2 - y1, z2 - z1
    ln = math.sqrt(dx * dx + dy * dy + dz * dz)
    dx, dy, dz = dx / ln, dy / ln, dz / ln
    ux, uy, uz = -dy, dx, 0.0
    ul = math.sqrt(ux * ux + uy * uy)
    if ul < 1e-6:
        ux, uy, uz = 1.0, 0.0, 0.0
    else:
        ux, uy, uz = ux / ul, uy / ul, 0.0
    vx, vy, vz = dy * uz - dz * uy, dz * ux - dx * uz, dx * uy - dy * ux

    def pt(a, t):
        c, s = math.cos(a), math.sin(a)
        return (x1 + t * dx + r * (c * ux + s * vx),
                y1 + t * dy + r * (c * uy + s * vy),
                z1 + t * dz + r * (c * uz + s * vz))

    tris = []
    for j in range(seg):
        a0 = 2 * math.pi * j / seg
        a1 = 2 * math.pi * (j + 1) / seg
        b, c = pt(a0, 0), pt(a1, 0)
        d, e = pt(a0, ln), pt(a1, ln)
        tris.append((b, d, c))
        tris.append((c, d, e))
        tris.append(((x1, y1, z1), c, b))
        tris.append(((x2, y2, z2), d, e))
    return tris


# Échelle 1/5,5 (T-28 réel 12,22 m -> modèle 2,2 m). Pilote assis réel ~1,35 m -> ~245 mm.
tris = []

# --- Siège / bassin ---
tris += box(90, 85, 34, cz=17)
tris += uv_sphere(42, 40, 20, cz=34)

# --- Torse (combinaison) ---
tris += cylinder(38, 110, cz=90, r_top=46)
tris += uv_sphere(34, 30, 40, cy=-8, cz=95)
# Zip central
tris += box(4, 5, 105, cy=-42, cz=90)
# Bretelles + boucles
tris += box(13, 6, 100, cx=-22, cy=-41, cz=92)
tris += box(13, 6, 100, cx=22, cy=-41, cz=92)
tris += box(16, 8, 10, cx=-22, cy=-42, cz=70)
tris += box(16, 8, 10, cx=22, cy=-42, cz=70)
# Poches poitrine
tris += box(18, 6, 22, cx=-26, cy=-38, cz=72)
tris += box(18, 6, 22, cx=26, cy=-38, cz=72)

# --- Cou et tête ---
tris += cylinder(14, 16, cz=150)
tris += uv_sphere(16, 17, 21, cz=172)
tris += uv_sphere(12, 12, 10, cy=-6, cz=165)          # machoire
tris += uv_sphere(3, 3, 4, cy=-16.5, cz=173, seg=14, ring=8)  # nez
for sx in (-6, 6):
    tris += uv_sphere(2.4, 1.6, 2.4, cx=sx, cy=-14.8, cz=175, seg=12, ring=8)  # yeux
tris += uv_sphere(4, 1.6, 1.6, cy=-13.5, cz=167, seg=12, ring=8)  # bouche
for sx in (-15.5, 15.5):
    tris += uv_sphere(3.2, 4, 4.5, cx=sx, cy=-1, cz=172, seg=12, ring=8)  # oreilles

# --- Casque intégral ---
tris += uv_sphere(18.5, 19.5, 22.5, cz=174, zmin=0.05)
tris += torus(18.6, 2.8, cz=176, seg=SEG, tube=10)          # bandeau
tris += torus(19.0, 1.5, cz=176, axis="y", seg=SEG, tube=8)  # sangle
tris += cylinder(6, 6, cx=-17.5, cy=-1, cz=173, seg=18, axis="x")  # oreillettes
tris += cylinder(6, 6, cx=17.5, cy=-1, cz=173, seg=18, axis="x")
# Lunettes sur les yeux
for sx in (-7.5, 7.5):
    tris += torus(6.2, 1.7, cx=sx, cy=-16, cz=175, axis="y", seg=22, tube=8)
    tris += uv_sphere(5.6, 2, 5.6, cx=sx, cy=-17.2, cz=175, seg=18, ring=10)
tris += box(5, 3, 3, cy=-16, cz=175)  # pont
# Micro
tris += rod((-17.5, -1, 171), (-3.5, -12, 166), 1.2, seg=10)
tris += uv_sphere(2.4, 2.4, 2.4, cx=-2.5, cy=-12.5, cz=165.5, seg=10, ring=6)

# --- Bras droit LEVÉ, index pointé vers le haut ---
tris += rod((44, 0, 128), (58, -6, 165), 13)    # bras
tris += rod((58, -6, 165), (63, -9, 203), 11)   # avant-bras
tris += uv_sphere(8.5, 8, 8.5, cx=63, cy=-9, cz=208, seg=16, ring=10)  # main
tris += rod((63, -9, 213), (63, -9, 240), 2.6, seg=10)  # index levé
tris += uv_sphere(3, 3, 5, cx=60.5, cy=-9, cz=213, seg=10, ring=6)   # pouce
# Épaule droite
tris += uv_sphere(15, 14, 13, cx=44, cy=0, cz=130, seg=18, ring=12)

# --- Bras gauche posé sur la cuisse ---
tris += rod((-44, 0, 128), (-52, -28, 100), 13)
tris += rod((-52, -28, 100), (-42, -72, 48), 11)
tris += uv_sphere(8, 7.5, 8, cx=-40, cy=-76, cz=44, seg=16, ring=10)  # main sur genou
tris += uv_sphere(15, 14, 13, cx=-44, cy=0, cz=130, seg=18, ring=12)

# --- Jambes (pose assise, genoux pliés) ---
for sx in (-30, 30):
    tris += rod((sx, -5, 30), (sx + 2, -82, 34), 20)   # cuisse
    tris += rod((sx + 2, -82, 34), (sx + 2, -84, 10), 15)  # mollet
    tris += box(22, 38, 14, cx=sx + 2, cy=-92, cz=7)   # botte
    tris += box(16, 6, 20, cx=sx + 2, cy=-70, cz=30)   # sangle cuisse
    tris += box(18, 6, 18, cx=sx + 2, cy=-62, cz=28)   # poche cuisse


def write_stl(path, triangles):
    with open(path, "wb") as f:
        f.write(b"Pilote WWII assis T-28 echelle 1:5.5 - binary STL".ljust(80, b"\0"))
        f.write(struct.pack("<I", len(triangles)))
        for a, b, c in triangles:
            ux, uy, uz = b[0] - a[0], b[1] - a[1], b[2] - a[2]
            vx, vy, vz = c[0] - a[0], c[1] - a[1], c[2] - a[2]
            nx = uy * vz - uz * vy
            ny = uz * vx - ux * vz
            nz = ux * vy - uy * vx
            ln = math.sqrt(nx * nx + ny * ny + nz * nz) or 1.0
            f.write(struct.pack("<3f", nx / ln, ny / ln, nz / ln))
            for p in (a, b, c):
                f.write(struct.pack("<3f", *p))
            f.write(struct.pack("<H", 0))


write_stl("/workspace/pilote_T28_assis.stl", tris)

zs = [p[2] for t in tris for p in t]
xs = [p[0] for t in tris for p in t]
ys = [p[1] for t in tris for p in t]
print("triangles:", len(tris))
print("dimensions mm: %.1f x %.1f x %.1f (LxPxH)" % (max(xs) - min(xs), max(ys) - min(ys), max(zs) - min(zs)))
