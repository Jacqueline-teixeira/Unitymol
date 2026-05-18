import math
import os
import __builtin__

DATA_FILE = r"C:\Users\acer_\Downloads\files\slab_H2O_min.data"
OUT_DIR = r"C:\Users\acer_\Downloads\files"

OUTPUT_TXT = os.path.join(OUT_DIR, "mapa_2D_H2O_Pt111.txt")
OUTPUT_PDB = os.path.join(OUT_DIR, "mapa_2D_H2O_Pt111.pdb")

NX = 21
NY = 21

DX = 6.0
DY = 6.0

CUTOFF = 8.0

EPS_PtO = 0.1024
SIG_PtO = 3.085

EPS_PtH = 0.0063
SIG_PtH = 2.640


def to_float(x):
    return __builtin__.float(x)


def dist_pos(a, b):

    dx = a[0] - b[0]
    dy = a[1] - b[1]
    dz = a[2] - b[2]

    return math.sqrt(dx * dx + dy * dy + dz * dz)


def lj_energy(r, eps, sig):

    e = 0.0

    if r >= 0.5 and r < CUTOFF:

        sr6 = (sig / r) ** 6
        sr12 = sr6 * sr6

        e = 4.0 * eps * (sr12 - sr6)

    return e


def ler_lammps_data(path):

    atoms = []
    section = ""

    f = open(path, "r")
    lines = f.readlines()
    f.close()

    for raw in lines:

        line = raw.strip()

        if line == "":
            pass

        elif line.startswith("#"):
            pass

        elif line.startswith("Atoms"):
            section = "atoms"

        elif line.startswith("Velocities"):
            section = ""

        elif line.startswith("Bonds"):
            section = ""

        elif line.startswith("Angles"):
            section = ""

        else:

            if section == "atoms":

                parts = line.split()

                if len(parts) >= 5:

                    try:

                        atom_id = int(parts[0])
                        atom_type = int(parts[1])

                        x = to_float(parts[2])
                        y = to_float(parts[3])
                        z = to_float(parts[4])

                        elem = "X"

                        if atom_type == 1:
                            elem = "H"

                        if atom_type == 2:
                            elem = "Pt"

                        if atom_type == 3:
                            elem = "O"

                        atoms.append(
                            [atom_id, atom_type, elem, x, y, z]
                        )

                    except Exception:
                        pass

    return atoms


def energia_h2o_pt(pt_atoms, o_pos, h_positions):

    e_pto = 0.0
    e_pth = 0.0

    for pt in pt_atoms:

        pt_pos = pt[1]

        r_o = dist_pos(pt_pos, o_pos)

        if r_o < CUTOFF:

            e_pto = e_pto + lj_energy(
                r_o,
                EPS_PtO,
                SIG_PtO
            )

        for hp in h_positions:

            r_h = dist_pos(pt_pos, hp)

            if r_h < CUTOFF:

                e_pth = e_pth + lj_energy(
                    r_h,
                    EPS_PtH,
                    SIG_PtH
                )

    return [e_pto, e_pth, e_pto + e_pth]


def escrever_pdb_mapa(path, points):

    f = open(path, "w")

    serial = 1

    for p in points:

        x = p[0]
        y = p[1]
        z = p[2]

        f.write(
            "HETATM%5d  Ne  MAP A%4d    %8.3f%8.3f%8.3f\n"
            % (
                serial,
                serial,
                x,
                y,
                z
            )
        )

        serial = serial + 1

    f.write("END\n")
    f.close()


print "============================================"
print "Mapa 2D E(x,y) H2O / Pt111"
print "============================================"

if os.path.isfile(DATA_FILE) == False:

    print "Arquivo nao encontrado:"
    print DATA_FILE

else:

    atoms = ler_lammps_data(DATA_FILE)

    pt_atoms = []
    o_atoms = []
    h_atoms = []

    for a in atoms:

        elem = a[2]
        pos = [a[3], a[4], a[5]]

        if elem == "Pt":

            pt_atoms.append(
                [a[0], pos]
            )

        if elem == "O":

            o_atoms.append(
                [a[0], pos]
            )

        if elem == "H":

            h_atoms.append(
                [a[0], pos]
            )

    print "Pt: " + str(len(pt_atoms))
    print "O: " + str(len(o_atoms))
    print "H: " + str(len(h_atoms))

    if len(o_atoms) == 0:

        print "Oxigenio nao encontrado"

    elif len(h_atoms) < 2:

        print "H insuficientes"

    else:

        o_ref = o_atoms[0][1]

        h_ref = []

        for h in h_atoms:
            h_ref.append(h[1])

        mapa_points = []
        mapa_results = []

        e_min = 999999.0
        xmin = 0.0
        ymin = 0.0

        for ix in range(NX):

            tx = (
                to_float(ix)
                /
                to_float(NX - 1)
            )

            dx = -0.5 * DX + tx * DX

            for iy in range(NY):

                ty = (
                    to_float(iy)
                    /
                    to_float(NY - 1)
                )

                dy = -0.5 * DY + ty * DY

                ox = o_ref[0] + dx
                oy = o_ref[1] + dy
                oz = o_ref[2]

                o_pos = [ox, oy, oz]

                h_positions = []

                for h in h_ref:

                    hx = h[0] + dx
                    hy = h[1] + dy
                    hz = h[2]

                    h_positions.append(
                        [hx, hy, hz]
                    )

                e_vals = energia_h2o_pt(
                    pt_atoms,
                    o_pos,
                    h_positions
                )

                e_pto = e_vals[0]
                e_pth = e_vals[1]
                e_tot = e_vals[2]

                mapa_results.append(
                    [
                        ox,
                        oy,
                        oz,
                        e_pto,
                        e_pth,
                        e_tot
                    ]
                )

                mapa_points.append(
                    [
                        ox,
                        oy,
                        oz
                    ]
                )

                if e_tot < e_min:

                    e_min = e_tot
                    xmin = ox
                    ymin = oy

        f = open(OUTPUT_TXT, "w")

        f.write(
            "Mapa 2D E(x,y) H2O / Pt111\n"
        )

        f.write(
            "x_O(A)   y_O(A)   z_O(A)   E_total(eV)\n"
        )

        print " "
        print "x_O(A)   y_O(A)   E_total(eV)"

        for r in mapa_results:

            x = r[0]
            y = r[1]
            e = r[5]

            f.write(
                "%10.4f  %10.4f  %10.4f  %12.6f\n"
                % (
                    r[0],
                    r[1],
                    r[2],
                    r[5]
                )
            )

            print "%10.4f  %10.4f  %12.6f" % (
                x,
                y,
                e
            )

        f.write("\n")

        f.write(
            "Energia minima = %.6f eV\n"
            % e_min
        )

        f.write(
            "xmin = %.4f A\n"
            % xmin
        )

        f.write(
            "ymin = %.4f A\n"
            % ymin
        )

        f.close()

        escrever_pdb_mapa(
            OUTPUT_PDB,
            mapa_points
        )

        print " "
        print "TXT salvo:"
        print OUTPUT_TXT

        print "PDB do mapa salvo:"
        print OUTPUT_PDB

        print " "
        print "Minimo energetico:"
        print "%.6f eV" % e_min

        print "Posicao minima:"
        print "x = %.4f A" % xmin
        print "y = %.4f A" % ymin

        try:

            load(OUTPUT_PDB)

            print "Mapa carregado no UnityMol"

        except Exception as e:

            print "Falha ao carregar mapa"
            print str(e)

        print "============================================"
        print "Mapa 2D concluido"
        print "============================================"