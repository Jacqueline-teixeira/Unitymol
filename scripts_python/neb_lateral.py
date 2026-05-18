import math
import os
import __builtin__

DATA_FILE = r"C:\Users\acer_\Downloads\files\slab_H2O_min.data"
OUT_DIR = r"C:\Users\acer_\Downloads\files"

OUTPUT_TXT = os.path.join(OUT_DIR, "neb_lateral_scan.txt")
OUTPUT_PDB = os.path.join(OUT_DIR, "neb_lateral_scan.pdb")

N_FRAMES = 31

CUTOFF = 8.0

EPS_PtO = 0.1024
SIG_PtO = 3.085

EPS_PtH = 0.0063
SIG_PtH = 2.640

PT_NEIGHBOR_DIST = 2.85
PT_TOL = 0.35

Z_SURF = 19.0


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


def escrever_pdb_frames(
    path,
    pt_atoms,
    frames
):

    f = open(path, "w")

    for i in range(len(frames)):

        frame = frames[i]

        o_pos = frame[0]
        h_positions = frame[1]

        f.write("MODEL %8d\n" % (i + 1))

        serial = 1

        for pt in pt_atoms:

            p = pt[1]

            f.write(
                "HETATM%5d  Pt  PT  A%4d    %8.3f%8.3f%8.3f\n"
                % (
                    serial,
                    1,
                    p[0],
                    p[1],
                    p[2]
                )
            )

            serial = serial + 1

        f.write(
            "HETATM%5d  O   WAT B%4d    %8.3f%8.3f%8.3f\n"
            % (
                serial,
                1,
                o_pos[0],
                o_pos[1],
                o_pos[2]
            )
        )

        serial = serial + 1

        for hp in h_positions:

            f.write(
                "HETATM%5d  H   WAT B%4d    %8.3f%8.3f%8.3f\n"
                % (
                    serial,
                    1,
                    hp[0],
                    hp[1],
                    hp[2]
                )
            )

            serial = serial + 1

        f.write("ENDMDL\n")

    f.write("END\n")
    f.close()


print "============================================"
print "NEB lateral simplificado H2O / Pt111"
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

            pt_atoms.append([a[0], pos])

        if elem == "O":

            o_atoms.append([a[0], pos])

        if elem == "H":

            h_atoms.append([a[0], pos])

    print "Pt: " + str(len(pt_atoms))
    print "O: " + str(len(o_atoms))
    print "H: " + str(len(h_atoms))

    pt_surface = []

    for pt in pt_atoms:

        if pt[1][2] >= Z_SURF:
            pt_surface.append(pt)

    print "Pt superficie: " + str(len(pt_surface))

    if len(pt_surface) < 2:

        print "Superficie insuficiente"

    elif len(o_atoms) == 0:

        print "Oxigenio nao encontrado"

    elif len(h_atoms) < 2:

        print "H insuficientes"

    else:

        pt_ref = pt_surface[0]

        pt_neighbor = None

        for pt in pt_surface[1:]:

            d = dist_pos(
                pt_ref[1],
                pt[1]
            )

            if abs(d - PT_NEIGHBOR_DIST) < PT_TOL:

                pt_neighbor = pt
                break

        if pt_neighbor == None:

            print "Vizinho Pt nao encontrado"

        else:

            print "Pt inicial: " + str(pt_ref[0])
            print "Pt final: " + str(pt_neighbor[0])

            o_ref = o_atoms[0][1]

            h_ref = []

            for h in h_atoms:
                h_ref.append(h[1])

            dx_total = (
                pt_neighbor[1][0]
                - pt_ref[1][0]
            )

            dy_total = (
                pt_neighbor[1][1]
                - pt_ref[1][1]
            )

            frames = []
            results = []

            e_min = 999999.0
            s_min = 0.0

            for i in range(N_FRAMES):

                t = (
                    to_float(i)
                    /
                    to_float(N_FRAMES - 1)
                )

                dx = t * dx_total
                dy = t * dy_total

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

                results.append(
                    [
                        t,
                        ox,
                        oy,
                        e_pto,
                        e_pth,
                        e_tot
                    ]
                )

                frames.append(
                    [
                        o_pos,
                        h_positions
                    ]
                )

                if e_tot < e_min:

                    e_min = e_tot
                    s_min = t

            f = open(OUTPUT_TXT, "w")

            f.write(
                "NEB lateral simplificado\n"
            )

            f.write(
                "s   x_O   y_O   E_total(eV)\n"
            )

            print " "
            print "s   x_O   y_O   E_total(eV)"

            for r in results:

                s = r[0]
                x = r[1]
                y = r[2]
                e = r[5]

                f.write(
                    "%8.4f  %8.3f  %8.3f  %12.6f\n"
                    % (
                        s,
                        x,
                        y,
                        e
                    )
                )

                print "%8.4f  %8.3f  %8.3f  %12.6f" % (
                    s,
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
                "s minimo = %.4f\n"
                % s_min
            )

            f.close()

            escrever_pdb_frames(
                OUTPUT_PDB,
                pt_atoms,
                frames
            )

            print " "
            print "TXT salvo:"
            print OUTPUT_TXT

            print "PDB salvo:"
            print OUTPUT_PDB

            print " "
            print "Energia minima:"
            print "%.6f eV" % e_min

            print "s minimo:"
            print "%.4f" % s_min

            try:

                load(OUTPUT_PDB)

                print "Frames carregados"

            except Exception as e:

                print "Falha ao carregar frames"
                print str(e)

            print "============================================"
            print "NEB lateral concluido"
            print "============================================"