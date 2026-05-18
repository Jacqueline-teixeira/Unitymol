import math
import os
import __builtin__

DATA_FILE = r"C:\Users\acer_\Downloads\files\slab_H2O_min.data"
OUT_DIR = r"C:\Users\acer_\Downloads\files"

OUTPUT_TXT = os.path.join(OUT_DIR, "scan_Ez_H2O_Pt111.txt")
OUTPUT_PDB = os.path.join(OUT_DIR, "scan_Ez_frames_H2O_Pt111.pdb")

Z_MIN = 20.0
Z_MAX = 35.0
N_STEPS = 31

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

                        atoms.append([atom_id, atom_type, elem, x, y, z])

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
            e_pto = e_pto + lj_energy(r_o, EPS_PtO, SIG_PtO)

        for hp in h_positions:

            r_h = dist_pos(pt_pos, hp)

            if r_h < CUTOFF:
                e_pth = e_pth + lj_energy(r_h, EPS_PtH, SIG_PtH)

    return [e_pto, e_pth, e_pto + e_pth]


def escrever_pdb_frames(path, pt_atoms, o_ref, h_ref, results):
    f = open(path, "w")

    for i in range(len(results)):

        z_target = results[i][0]
        dz = z_target - o_ref[2]

        o_pos = [o_ref[0], o_ref[1], o_ref[2] + dz]

        h_positions = []

        for h in h_ref:
            h_positions.append([h[0], h[1], h[2] + dz])

        f.write("MODEL %8d\n" % (i + 1))

        serial = 1

        for pt in pt_atoms:

            p = pt[1]

            f.write(
                "HETATM%5d  Pt  PT  A%4d    %8.3f%8.3f%8.3f\n"
                % (serial, 1, p[0], p[1], p[2])
            )

            serial = serial + 1

        f.write(
            "HETATM%5d  O   WAT B%4d    %8.3f%8.3f%8.3f\n"
            % (serial, 1, o_pos[0], o_pos[1], o_pos[2])
        )

        serial = serial + 1

        for hp in h_positions:

            f.write(
                "HETATM%5d  H   WAT B%4d    %8.3f%8.3f%8.3f\n"
                % (serial, 1, hp[0], hp[1], hp[2])
            )

            serial = serial + 1

        f.write("ENDMDL\n")

    f.write("END\n")
    f.close()


print "============================================"
print "Scan E(z) com frames H2O / Pt111"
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

    if len(o_atoms) == 0:

        print "Oxigenio nao encontrado"

    elif len(h_atoms) < 2:

        print "Hidrogenios insuficientes"

    else:

        o_ref = o_atoms[0][1]

        h_ref = []

        for h in h_atoms:
            h_ref.append(h[1])

        results = []

        e_min = 999999.0
        z_min_energy = 0.0

        for i in range(N_STEPS):

            t = to_float(i) / to_float(N_STEPS - 1)

            z_target = Z_MIN + t * (Z_MAX - Z_MIN)

            dz = z_target - o_ref[2]

            o_pos = [o_ref[0], o_ref[1], o_ref[2] + dz]

            h_positions = []

            for h in h_ref:
                h_positions.append([h[0], h[1], h[2] + dz])

            e_vals = energia_h2o_pt(pt_atoms, o_pos, h_positions)

            e_pto = e_vals[0]
            e_pth = e_vals[1]
            e_tot = e_vals[2]

            results.append([z_target, e_pto, e_pth, e_tot])

            if e_tot < e_min:
                e_min = e_tot
                z_min_energy = z_target

        f = open(OUTPUT_TXT, "w")

        f.write("Scan E(z) H2O / Pt111\n")
        f.write("z_O(A)    E_PtO(eV)    E_PtH(eV)    E_total(eV)    E_total(kJ/mol)\n")

        print " "
        print "z_O(A)    E_PtO(eV)    E_PtH(eV)    E_total(eV)"

        for r in results:

            z = r[0]
            e_pto = r[1]
            e_pth = r[2]
            e_tot = r[3]
            e_kj = e_tot * 96.485

            f.write(
                "%8.3f  %12.6f  %12.6f  %12.6f  %12.4f\n"
                % (z, e_pto, e_pth, e_tot, e_kj)
            )

            print "%8.3f  %12.6f  %12.6f  %12.6f" % (
                z,
                e_pto,
                e_pth,
                e_tot
            )

        f.write("\n")
        f.write("Minimo energetico:\n")
        f.write("z_min = %.4f A\n" % z_min_energy)
        f.write("E_min = %.6f eV\n" % e_min)
        f.write("E_min = %.4f kJ/mol\n" % (e_min * 96.485))

        f.close()

        escrever_pdb_frames(OUTPUT_PDB, pt_atoms, o_ref, h_ref, results)

        print " "
        print "Tabela salva:"
        print OUTPUT_TXT

        print "PDB com Pt111 + frames H2O salvo:"
        print OUTPUT_PDB

        print " "
        print "Minimo energetico:"
        print "z_min = %.4f A" % z_min_energy
        print "E_min = %.6f eV" % e_min
        print "E_min = %.4f kJ/mol" % (e_min * 96.485)

        try:
            load(OUTPUT_PDB)
            print "Frames carregados no UnityMol"
        except Exception as e:
            print "Nao foi possivel carregar os frames"
            print str(e)

        print "============================================"
        print "Scan concluido"
        print "============================================"