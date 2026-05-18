import math
import os
import __builtin__

DATA_FILE = r"C:\Users\acer_\Downloads\files\slab_H2O_min.data"
OUT_DIR = r"C:\Users\acer_\Downloads\files"

N_FRAMES = 12
Z_START = 35.0
CUTOFF = 8.0

EPS_PtO = 0.1024
SIG_PtO = 3.085
EPS_PtH = 0.0063
SIG_PtH = 2.640

BEAD_ELEMENT = "Ne"


def to_float(x):
    return __builtin__.float(x)


def dist_pos(a, b):
    dx = a[0] - b[0]
    dy = a[1] - b[1]
    dz = a[2] - b[2]
    return math.sqrt(dx * dx + dy * dy + dz * dz)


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


def lj_energy(r, eps, sig):
    e = 0.0

    if r >= 0.5 and r < CUTOFF:
        sr6 = (sig / r) ** 6
        sr12 = sr6 * sr6
        e = 4.0 * eps * (sr12 - sr6)

    return e


def escrever_pdb_frame(path, atoms, frame_index):
    f = open(path, "w")

    f.write("MODEL %8d\n" % (frame_index + 1))

    serial = 1

    for a in atoms:

        elem = a[0]
        x = a[1]
        y = a[2]
        z = a[3]

        res = "MOL"

        if elem == "Pt":
            res = "PT"

        if elem == "O" or elem == "H":
            res = "WAT"

        f.write(
            "HETATM%5d  %-2s  %-3s A%4d    %8.3f%8.3f%8.3f\n"
            % (serial, elem, res, 1, x, y, z)
        )

        serial = serial + 1

    f.write("ENDMDL\n")
    f.write("END\n")

    f.close()


def escrever_pdb_multimodel(path, frames):
    f = open(path, "w")

    for i in range(len(frames)):

        f.write("MODEL %8d\n" % (i + 1))

        serial = 1

        frame = frames[i]

        for a in frame:

            elem = a[0]
            x = a[1]
            y = a[2]
            z = a[3]

            res = "MOL"

            if elem == "Pt":
                res = "PT"

            if elem == "O" or elem == "H":
                res = "WAT"

            f.write(
                "HETATM%5d  %-2s  %-3s A%4d    %8.3f%8.3f%8.3f\n"
                % (serial, elem, res, 1, x, y, z)
            )

            serial = serial + 1

        f.write("ENDMDL\n")

    f.write("END\n")
    f.close()


def escrever_pdb_linha(path, points):
    f = open(path, "w")

    serial = 1

    for p in points:

        f.write(
            "HETATM%5d  Ne  MEP A%4d    %8.3f%8.3f%8.3f\n"
            % (serial, serial, p[0], p[1], p[2])
        )

        serial = serial + 1

    f.write("END\n")
    f.close()


print "============================================"
print "MEP H2O / Pt111 - IronPython UnityMol"
print "============================================"

if os.path.isfile(DATA_FILE) == False:

    print "Arquivo nao encontrado:"
    print DATA_FILE

else:

    atoms = ler_lammps_data(DATA_FILE)

    print "Atomos lidos: " + str(len(atoms))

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

        o_final = o_atoms[0][1]

        h_final = []

        for h in h_atoms:
            h_final.append(h[1])

        dz = Z_START - o_final[2]

        o_start = [o_final[0], o_final[1], o_final[2] + dz]

        h_start = []

        for h in h_final:
            h_start.append([h[0], h[1], h[2] + dz])

        frames = []
        com_points = []
        energies = []

        for k in range(N_FRAMES):

            t = to_float(k) / to_float(N_FRAMES - 1)

            ox = o_start[0] + t * (o_final[0] - o_start[0])
            oy = o_start[1] + t * (o_final[1] - o_start[1])
            oz = o_start[2] + t * (o_final[2] - o_start[2])

            o_pos = [ox, oy, oz]

            h_positions = []

            for j in range(len(h_final)):

                hs = h_start[j]
                hf = h_final[j]

                hx = hs[0] + t * (hf[0] - hs[0])
                hy = hs[1] + t * (hf[1] - hs[1])
                hz = hs[2] + t * (hf[2] - hs[2])

                h_positions.append([hx, hy, hz])

            frame = []

            for pt in pt_atoms:
                p = pt[1]
                frame.append(["Pt", p[0], p[1], p[2]])

            frame.append(["O", o_pos[0], o_pos[1], o_pos[2]])

            for hp in h_positions:
                frame.append(["H", hp[0], hp[1], hp[2]])

            frames.append(frame)

            cx = o_pos[0]
            cy = o_pos[1]
            cz = o_pos[2]

            if len(h_positions) >= 2:
                cx = (o_pos[0] + h_positions[0][0] + h_positions[1][0]) / 3.0
                cy = (o_pos[1] + h_positions[0][1] + h_positions[1][1]) / 3.0
                cz = (o_pos[2] + h_positions[0][2] + h_positions[1][2]) / 3.0

            com_points.append([cx, cy, cz])

            e_total = 0.0

            for pt in pt_atoms:

                pt_pos = pt[1]

                r_o = dist_pos(pt_pos, o_pos)

                if r_o < CUTOFF:
                    e_total = e_total + lj_energy(r_o, EPS_PtO, SIG_PtO)

                for hp in h_positions:

                    r_h = dist_pos(pt_pos, hp)

                    if r_h < CUTOFF:
                        e_total = e_total + lj_energy(r_h, EPS_PtH, SIG_PtH)

            energies.append(e_total)

        e_ref = energies[0]

        print " "
        print "Frame  z_COM(A)  E_LJ(eV)  dE(eV)"

        for i in range(len(energies)):

            de = energies[i] - e_ref

            print "%5d  %8.3f  %9.4f  %+8.4f" % (
                i,
                com_points[i][2],
                energies[i],
                de
            )

        path_traj = os.path.join(OUT_DIR, "mep_trajectory.pdb")
        path_line = os.path.join(OUT_DIR, "mep_path_line.pdb")

        escrever_pdb_multimodel(path_traj, frames)
        escrever_pdb_linha(path_line, com_points)

        print " "
        print "Trajetoria salva:"
        print path_traj

        print "Linha MEP salva:"
        print path_line

        try:
            load(path_traj)
            print "Trajetoria carregada no UnityMol"
        except Exception as e:
            print "Nao foi possivel carregar trajetoria"
            print str(e)

        try:
            load(path_line)
            print "Linha MEP carregada no UnityMol"
        except Exception as e:
            print "Nao foi possivel carregar linha MEP"
            print str(e)

        try:
            select("mep_path_line", "mep_line_all")
            showSelection("mep_line_all", "hb")
            setRepSize("mep_line_all", "hb", 0.35)
            print "Linha MEP exibida"
        except Exception as e:
            print "Aviso visual linha MEP"
            print str(e)

        print "============================================"
        print "MEP concluido"
        print "============================================"