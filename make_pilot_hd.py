import math
import struct

SEG = 48
RING = 30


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


def rod(p1, p2, r1, r2=None, seg=14):
    if r2 is None:
        r2 = r1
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

    def pt(a, t, r):
        c, s = math.cos(a), math.sin(a)
        return (x1 + t * dx + r * (c * ux + s * vx),
                y1 + t * dy + r * (c * uy + s * vy),
                z1 + t * dz + r * (c * uz + s * vz))

    tris = []
    for j in range(seg):
        a0 = 2 * math.pi * j / seg
        a1 = 2 * math.pi * (j + 1) / seg
        b, c = pt(a0, 0, r1), pt(a1, 0, r1)
        d, e = pt(a0, ln, r2), pt(a1, ln, r2)
        tris.append((b, d, c))
        tris.append((c, d, e))
        tris.append(((x1, y1, z1), c, b))
        tris.append(((x2, y2, z2), d, e))
    return tris


def limb(*joints, r_start=12, r_end=None, seg=14, joint_seg=18):
    if r_end is None:
        r_end = r_start * 0.75
    tris = []
    n = len(joints)
    for i in range(n - 1):
        r1 = r_start + (r_end - r_start) * i / (n - 1)
        r2 = r_start + (r_end - r_start) * (i + 1) / (n - 1)
        tris += rod(joints[i], joints[i + 1], r1, r2, seg=seg)
        tris += uv_sphere(r1 * 1.05, r1 * 1.05, r1 * 1.05, *joints[i + 1], seg=joint_seg, ring=joint_seg // 2 + 2)
    return tris


def finger(base, tip, r=2.2, mid=None):
    if mid is None:
        return rod(base, tip, r, r * 0.8, seg=10)
    tris = rod(base, mid, r, r * 0.9, seg=10)
    tris += uv_sphere(r * 0.95, r * 0.95, r * 0.95, *mid, seg=10, ring=6)
    tris += rod(mid, tip, r * 0.9, r * 0.7, seg=10)
    tris += uv_sphere(r * 0.7, r * 0.7, r * 0.7, *tip, seg=8, ring=5)
    tris += uv_sphere(r * 0.55, r * 0.35, r * 0.55, cx=tip[0], cy=tip[1] - r * 0.4, cz=tip[2], seg=8, ring=5)  # ongle
    return tris


# Échelle 1/5,5. Avant = -y.
tris = []

# --- Bassin ---
tris += uv_sphere(44, 41, 20, cz=22)
tris += box(80, 78, 20, cz=8)
tris += uv_sphere(30, 28, 18, cy=6, cz=24)  # fessiers

# --- Abdomen avec abdos suggérés ---
tris += uv_sphere(35, 31, 30, cy=-2, cz=62)
for i in range(3):
    tris += uv_sphere(9, 7, 5, cy=-33, cz=52 + i * 12, seg=20, ring=12)
tris += uv_sphere(2.2, 2.2, 2.2, cy=-32, cz=64, seg=10, ring=6)  # nombril

# --- Thorax ---
tris += uv_sphere(42, 33, 38, cy=-6, cz=108)
tris += uv_sphere(17, 15, 19, cx=-16, cy=-30, cz=114)   # pectoraux
tris += uv_sphere(17, 15, 19, cx=16, cy=-30, cz=114)
tris += rod((-14, -32, 128), (14, -32, 128), 2.2, 2.2, seg=8)  # sternum
tris += rod((-30, -18, 132), (-14, -30, 126), 3, 3, seg=8)     # clavicules
tris += rod((30, -18, 132), (14, -30, 126), 3, 3, seg=8)
tris += uv_sphere(20, 16, 14, cy=2, cz=132)               # trapèzes
tris += uv_sphere(26, 18, 24, cy=10, cz=100)              # dorsaux
# Coutures + zip + bretelles + poches
tris += rod((-40, -10, 70), (-42, -30, 140), 1.2, 1.2, seg=8)
tris += rod((40, -10, 70), (42, -30, 140), 1.2, 1.2, seg=8)
tris += box(3.5, 4, 100, cy=-44, cz=95)
tris += box(2, 2.5, 6, cy=-45, cz=100)  # tirette
tris += box(12, 5, 95, cx=-21, cy=-43, cz=97)
tris += box(12, 5, 95, cx=21, cy=-43, cz=97)
tris += box(16, 7, 8, cx=-21, cy=-44, cz=84)   # boucles
tris += box(16, 7, 8, cx=21, cy=-44, cz=84)
tris += box(15, 5, 18, cx=-25, cy=-40, cz=80)
tris += box(15, 5, 18, cx=25, cy=-40, cz=80)
tris += box(15, 4, 3, cx=-25, cy=-41, cz=88)   # rabats
tris += box(15, 4, 3, cx=25, cy=-41, cz=88)
# Col
tris += torus(16, 5, cz=142, seg=SEG, tube=12)
tris += uv_sphere(16, 14, 6, cy=-8, cz=146, seg=20, ring=12)

# --- Cou ---
tris += rod((0, 0, 136), (0, -2, 156), 13, 11, seg=16)
tris += rod((-6, 4, 140), (-5, 2, 154), 3.5, 3, seg=8)   # sternocléido
tris += rod((6, 4, 140), (5, 2, 154), 3.5, 3, seg=8)

# --- Tête anatomique ---
tris += uv_sphere(16.5, 17.5, 21, cz=176)                       # crâne
tris += uv_sphere(15, 15.5, 18, cy=-4, cz=172)                   # visage
tris += uv_sphere(11, 10, 9, cy=-7, cz=162)                      # machoire
tris += uv_sphere(12, 8, 6, cy=-8, cz=166, seg=20, ring=12)      # menton
tris += uv_sphere(6, 4, 3, cy=-30, cz=178, seg=16, ring=10)      # front
tris += uv_sphere(3.2, 2.6, 5.5, cy=-16.8, cz=176, seg=18, ring=12)   # nez
tris += uv_sphere(2.8, 2.2, 2.8, cy=-18.5, cz=173.5, seg=10, ring=6)  # bout du nez
tris += uv_sphere(1.6, 1.3, 1.3, cx=-2.4, cy=-18.6, cz=173, seg=8, ring=5)
tris += uv_sphere(1.6, 1.3, 1.3, cx=2.4, cy=-18.6, cz=173, seg=8, ring=5)
for sx in (-6, 6):
    tris += uv_sphere(2.8, 1.8, 2.8, cx=sx, cy=-15, cz=178, seg=14, ring=8)    # yeux
    tris += uv_sphere(2.9, 1.6, 1.6, cx=sx, cy=-15.4, cz=179, seg=12, ring=7)  # paupière
    tris += uv_sphere(5.5, 2.2, 2.5, cx=sx, cy=-15.8, cz=181.5, seg=14, ring=8)  # sourcil
for sx in (-8, 8):
    tris += uv_sphere(4.5, 2.5, 4, cx=sx, cy=-13, cz=172, seg=14, ring=8)      # pommettes
tris += uv_sphere(5, 1.8, 1.8, cy=-15, cz=169, seg=14, ring=8)                 # lèvre sup
tris += uv_sphere(4.5, 1.7, 1.7, cy=-14.2, cz=167.2, seg=14, ring=8)          # lèvre inf
tris += rod((0, -17.5, 172), (0, -16.5, 168), 1.2, 1.2, seg=6)                 # philtrum
for sx in (-16, 16):
    tris += uv_sphere(3, 4.2, 5, cx=sx, cy=-1.5, cz=174, seg=14, ring=10)      # oreille
    tris += uv_sphere(1.5, 2.5, 3, cx=sx + (2 if sx > 0 else -2), cy=-1.5, cz=174, seg=10, ring=6)

# --- Casque ---
tris += uv_sphere(19, 20, 23, cz=178, zmin=0.02)
tris += uv_sphere(19.2, 20.2, 12, cz=186, zmin=0.55, seg=SEG, ring=RING)  # calotte sup
tris += torus(18.8, 2.6, cz=179, seg=SEG, tube=10)
tris += torus(19.2, 1.4, cz=179, axis="y", seg=SEG, tube=8)
tris += cylinder(6.2, 6, cx=-18, cy=-1.5, cz=175, seg=20, axis="x")
tris += cylinder(6.2, 6, cx=18, cy=-1.5, cz=175, seg=20, axis="x")
tris += uv_sphere(5, 5, 4, cx=-18, cy=-1.5, cz=175, seg=14, ring=8)  # coussinets
tris += uv_sphere(5, 5, 4, cx=18, cy=-1.5, cz=175, seg=14, ring=8)
# Lunettes
for sx in (-7.5, 7.5):
    tris += torus(6.4, 1.8, cx=sx, cy=-16.5, cz=178, axis="y", seg=24, tube=8)
    tris += uv_sphere(5.8, 2.1, 5.8, cx=sx, cy=-17.6, cz=178, seg=20, ring=12)
tris += uv_sphere(3, 2.5, 2.5, cy=-17.5, cz=178, seg=14, ring=8)
# Micro + jugulaire
tris += rod((-18, -1.5, 173), (-3.5, -12.5, 168), 1.2, 1.0, seg=10)
tris += uv_sphere(2.5, 2.5, 2.5, cx=-2.5, cy=-13, cz=167.5, seg=10, ring=6)
tris += rod((-18, -1.5, 172), (0, -13, 158), 1.1, seg=10)
tris += rod((18, -1.5, 172), (0, -13, 158), 1.1, seg=10)

# --- Bras droit levé ---
tris += uv_sphere(15, 14, 13, cx=46, cy=0, cz=130, seg=22, ring=14)          # deltoïde
tris += uv_sphere(11, 10, 12, cx=50, cy=-4, cz=138, seg=18, ring=12)         # biceps
tris += limb((46, 0, 130), (60, -8, 162), r_start=13.5, r_end=11.5)
tris += uv_sphere(11, 10, 10, cx=60, cy=-8, cz=162, seg=16, ring=10)         # coude
tris += uv_sphere(9, 8, 11, cx=61, cy=-9, cz=182, seg=16, ring=10)           # triceps
tris += limb((60, -8, 162), (64, -10, 202), r_start=11.5, r_end=9)
tris += uv_sphere(8, 7, 8, cx=64, cy=-10, cz=202, seg=14, ring=9)            # poignet
# Main droite levée, index en l'air
tris += uv_sphere(8.5, 7, 10, cx=64, cy=-11, cz=208, seg=18, ring=12)         # paume
tris += finger((64, -14, 214), (64, -14, 226), r=2.7, mid=(64, -14.5, 220))
tris += rod((64, -14, 226), (64, -14, 244), 2.4, 2.0, seg=10)                # index (2e phalange)
tris += uv_sphere(2.2, 2.2, 2.2, cx=64, cy=-14, cz=245, seg=8, ring=5)
tris += uv_sphere(1.8, 1.2, 1.8, cx=64, cy=-15, cz=245, seg=8, ring=5)        # ongle index
for fx, ln in ((59.5, 12), (62, 13), (66.5, 12)):
    tris += finger((fx, -15, 211), (fx - 0.5, -17, 211 - ln), r=2.2, mid=(fx - 0.3, -16.5, 211 - ln * 0.55))
tris += finger((69, -7, 207), (73, -11, 201), r=2.4, mid=(71.5, -9, 204))     # pouce

# --- Bras gauche sur le genou ---
tris += uv_sphere(15, 14, 13, cx=-46, cy=0, cz=130, seg=22, ring=14)
tris += limb((-46, 0, 130), (-55, -26, 100), r_start=13.5, r_end=11.5)
tris += uv_sphere(11, 10, 10, cx=-55, cy=-26, cz=100, seg=16, ring=10)
tris += limb((-55, -26, 100), (-45, -72, 48), r_start=11.5, r_end=9)
tris += uv_sphere(8, 7, 8, cx=-45, cy=-72, cz=48, seg=14, ring=9)
tris += uv_sphere(8, 7, 9, cx=-43, cy=-76, cz=44, seg=18, ring=12)            # paume
for fx, ln in ((-47, 9), (-44.5, 10), (-42, 9)):
    tris += finger((fx, -81, 46), (fx, -85, 46 - ln), r=2.2, mid=(fx, -83.5, 46 - ln * 0.5))
tris += finger((-38.5, -73, 45), (-35, -77, 41), r=2.3, mid=(-37, -75, 43))  # pouce

# --- Jambes ---
for sx in (-28, 28):
    tris += limb((sx, -4, 26), (sx + 2, -80, 32), r_start=20, r_end=16)
    tris += uv_sphere(15, 14, 12, cx=sx + 1, cy=-40, cz=30, seg=18, ring=12)   # quadriceps
    tris += uv_sphere(16, 15, 13, cx=sx + 2, cy=-78, cz=34, seg=18, ring=12)   # genou
    tris += uv_sphere(10, 9, 8, cx=sx + 2, cy=-82, cz=34, seg=14, ring=9)      # rotule
    tris += limb((sx + 2, -80, 32), (sx + 2, -83, 12), r_start=16, r_end=10)
    tris += uv_sphere(11, 10, 9, cx=sx + 2, cy=-80, cz=24, seg=16, ring=10)    # mollet
    tris += uv_sphere(9, 8, 8, cx=sx + 2, cy=-84, cz=10, seg=14, ring=9)      # cheville
    # Botte
    tris += box(19, 34, 11, cx=sx + 2, cy=-92, cz=6)
    tris += uv_sphere(9.5, 16, 6, cx=sx + 2, cy=-106, cz=6, seg=16, ring=10)
    tris += box(20, 36, 4, cx=sx + 2, cy=-92, cz=1)                            # semelle
    tris += uv_sphere(9, 10, 6, cx=sx + 2, cy=-82, cz=5, seg=14, ring=8)       # talon
    for k in range(4):  # lacets
        tris += rod((sx - 6 + 0, -98 + k * 5, 11), (sx + 10, -98 + k * 5, 11), 1.1, 1.1, seg=6)
    tris += box(15, 5, 18, cx=sx + 2, cy=-68, cz=30)   # sangle
    tris += box(17, 5, 17, cx=sx + 2, cy=-58, cz=28)   # poche
    tris += box(16, 4, 3, cx=sx + 2, cy=-59, cz=36)     # rabat


def write_stl(path, triangles):
    with open(path, "wb") as f:
        f.write(b"Pilote WWII assis HD T-28 1:5.5 - binary STL".ljust(80, b"\0"))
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


write_stl("/workspace/pilote_T28_assis_hd.stl", tris)

zs = [p[2] for t in tris for p in t]
xs = [p[0] for t in tris for p in t]
ys = [p[1] for t in tris for p in t]
print("triangles:", len(tris))
print("dimensions mm: %.1f x %.1f x %.1f (LxPxH)" % (max(xs) - min(xs), max(ys) - min(ys), max(zs) - min(zs)))
