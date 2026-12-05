import math
import struct

SEG = 32
RING = 20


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
    zb = -h / 2
    zt = h / 2
    for j in range(seg):
        a0 = 2 * math.pi * j / seg
        a1 = 2 * math.pi * (j + 1) / seg
        b = _map_axis(r * math.cos(a0), r * math.sin(a0), zb, axis)
        c = _map_axis(r * math.cos(a1), r * math.sin(a1), zb, axis)
        d = _map_axis(r_top * math.cos(a0), r_top * math.sin(a0), zt, axis)
        e = _map_axis(r_top * math.cos(a1), r_top * math.sin(a1), zt, axis)
        b = (cx + b[0], cy + b[1], cz + b[2])
        c = (cx + c[0], cy + c[1], cz + c[2])
        d = (cx + d[0], cy + d[1], cz + d[2])
        e = (cx + e[0], cy + e[1], cz + e[2])
        cb = (cx, cy, cz + _map_axis(0, 0, zb, axis)[2] if axis == "z" else 0)
        ct = (cx, cy, cz)
        if axis == "z":
            cb = (cx, cy, cz + zb)
            ct = (cx, cy, cz + zt)
        elif axis == "y":
            cb = (cx, cy + zb, cz)
            ct = (cx, cy + zt, cz)
        else:
            cb = (cx + zb, cy, cz)
            ct = (cx + zt, cy, cz)
        tris.append((b, d, c))
        tris.append((c, d, e))
        if cap_bottom:
            tris.append((cb, c, b))
        if cap_top:
            tris.append((ct, d, e))
    return tris


def torus(R, r, cx=0.0, cy=0.0, cz=0.0, seg=SEG, tube=12, axis="z"):
    tris = []
    for i in range(seg):
        u0 = 2 * math.pi * i / seg
        u1 = 2 * math.pi * (i + 1) / seg
        for j in range(tube):
            v0 = 2 * math.pi * j / tube
            v1 = 2 * math.pi * (j + 1) / tube

            def pt(u, v):
                x = (R + r * math.cos(v)) * math.cos(u)
                y = (R + r * math.cos(v)) * math.sin(u)
                z = r * math.sin(v)
                return _map_axis(x, y, z, axis)

            a = pt(u0, v0)
            b = pt(u0, v1)
            c = pt(u1, v1)
            d = pt(u1, v0)
            a = (cx + a[0], cy + a[1], cz + a[2])
            b = (cx + b[0], cy + b[1], cz + b[2])
            c = (cx + c[0], cy + c[1], cz + c[2])
            d = (cx + d[0], cy + d[1], cz + d[2])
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
    ul = math.sqrt(ux * ux + uy * uy + uz * uz)
    if ul < 1e-6:
        ux, uy, uz = 1.0, 0.0, 0.0
    else:
        ux, uy, uz = ux / ul, uy / ul, uz / ul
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


tris = []

# --- Socle à deux niveaux ---
tris += cylinder(60, 8, cz=4)
tris += cylinder(52, 6, cz=11, r_top=48)

# --- Torse : veste évasée ---
tris += cylinder(20, 34, cz=34, r_top=42)
# Ventre/poitrine bombée
tris += uv_sphere(30, 26, 22, cy=-6, cz=36, seg=SEG, ring=RING)
# Col montant de la veste
tris += torus(23, 5.5, cz=53, seg=SEG, tube=12)
# Zip central
tris += box(2.5, 3, 30, cy=-38, cz=36)
# Bretelles d'épaule
tris += box(7, 4, 22, cx=-16, cy=-28, cz=44)
tris += box(7, 4, 22, cx=16, cy=-28, cz=44)

# --- Écharpe ---
tris += torus(15, 6, cz=58, seg=SEG, tube=14)
tris += box(10, 5, 22, cx=6, cy=-14, cz=48)  # pan retombant

# --- Cou ---
tris += cylinder(12, 12, cz=64)

# --- Tête ---
tris += uv_sphere(17, 18, 21, cz=86)
# Mâchoire / menton
tris += uv_sphere(12.5, 13, 11, cy=-5, cz=79, seg=SEG, ring=RING)
# Nez
tris += uv_sphere(3.2, 3.2, 4.5, cy=-17.5, cz=87, seg=16, ring=10)
# Yeux
for sx in (-6.5, 6.5):
    tris += uv_sphere(2.6, 1.8, 2.6, cx=sx, cy=-15.8, cz=89, seg=14, ring=8)
# Sourcils
tris += box(7, 1.6, 2, cx=-6.5, cy=-16.5, cz=92.5)
tris += box(7, 1.6, 2, cx=6.5, cy=-16.5, cz=92.5)
# Bouche
tris += uv_sphere(4.5, 1.8, 1.8, cy=-14.5, cz=81, seg=14, ring=8)
# Oreilles
for sx in (-16.5, 16.5):
    tris += uv_sphere(3.5, 4.5, 5, cx=sx, cy=-1, cz=86, seg=14, ring=10)

# --- Casque ---
tris += uv_sphere(19.5, 20.5, 22.5, cz=88, zmin=0.05)
# Bandeau du casque (horizontal)
tris += torus(19.6, 3.0, cz=90, seg=SEG, tube=10)
# Sangle des lunettes (front-arrière au-dessus du casque)
tris += torus(20.0, 1.6, cz=90, axis="y", seg=SEG, tube=8)
# Oreillettes du casque
tris += cylinder(6.5, 6, cx=-18.5, cy=-1, cz=87, seg=20, axis="x")
tris += cylinder(6.5, 6, cx=18.5, cy=-1, cz=87, seg=20, axis="x")

# --- Lunettes : cercles + verres + pont ---
for sx in (-8.5, 8.5):
    tris += torus(6.8, 1.8, cx=sx, cy=-17.5, cz=89, axis="y", seg=24, tube=8)
    tris += uv_sphere(6.2, 2.2, 6.2, cx=sx, cy=-18.6, cz=89, seg=20, ring=12)
tris += box(5, 3, 3, cy=-17.5, cz=89)

# --- Micro sur perche + embout ---
tris += rod((-18.5, -1, 85), (-4, -13, 80.5), 1.3, seg=10)
tris += uv_sphere(2.6, 2.6, 2.6, cx=-3, cy=-13.5, cz=80, seg=12, ring=8)
# Jugulaire du casque
tris += rod((-18.5, -1, 84), (0, -12, 74), 1.2, seg=10)
tris += rod((18.5, -1, 84), (0, -12, 74), 1.2, seg=10)

SCALE = 1.3
tris = [tuple(tuple(SCALE * c for c in p) for p in t) for t in tris]


def write_stl(path, triangles):
    with open(path, "wb") as f:
        f.write(b"Pilot bust T-28 WWII detailed - binary STL".ljust(80, b"\0"))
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


write_stl("/workspace/pilote_T28_buste.stl", tris)

zs = [p[2] for t in tris for p in t]
xs = [p[0] for t in tris for p in t]
ys = [p[1] for t in tris for p in t]
print("triangles:", len(tris))
print("dimensions mm: %.1f x %.1f x %.1f (LxPxH)" % (max(xs) - min(xs), max(ys) - min(ys), max(zs) - min(zs)))
