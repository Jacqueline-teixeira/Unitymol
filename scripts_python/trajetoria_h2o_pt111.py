from math import sin
from math import pi
import __builtin__

PDB_FILE = r"C:\Users\acer_\Downloads\StandaloneWindows64\StandaloneWindows64\complexo_Pt111_H2O.pdb"

OUTPUT_FILE = r"C:\Users\acer_\Downloads\StandaloneWindows64\StandaloneWindows64\trajetoria_h2o_pt111.pdb"

N_IMAGES = 30
CURVE_Y = 1.5
FINAL_Z = 20.0

water_atoms = []
pt_lines = []

f = open(PDB_FILE, "r")
lines = f.readlines()
f.close()

for line in lines:

    if line[0:4] == "ATOM" or line[0:6] == "HETATM":

        parts = line.split()

        atom_name = parts[2]

        x = __builtin__.float(parts[6])
        y = __builtin__.float(parts[7])
        z = __builtin__.float(parts[8])

        if atom_name == "O" or atom_name == "H":

            water_atoms.append([atom_name, x, y, z])

        else:

            pt_lines.append(line)

if len(water_atoms) < 3:

    print "H2O nao encontrada"

else:

    found_O = False

    for atom in water_atoms:

        if atom[0] == "O":

            x0 = atom[1]
            y0 = atom[2]
            z0 = atom[3]

            found_O = True
            break

    if found_O == False:

        print "Oxigenio nao encontrado"

    else:

        xf = x0 + 2.0
        yf = y0 + 1.0
        zf = FINAL_Z

        out = open(OUTPUT_FILE, "w")

        for i in range(N_IMAGES):

            t = __builtin__.float(i) / __builtin__.float(N_IMAGES - 1)

            xO = x0 + t * (xf - x0)
            yO = y0 + t * (yf - y0)
            zO = z0 + t * (zf - z0)

            yO = yO + CURVE_Y * sin(pi * t)

            dx = xO - x0
            dy = yO - y0
            dz = zO - z0

            out.write("MODEL %8d\n" % (i + 1))

            for pline in pt_lines:

                out.write(pline)

            atom_id = 1

            for atom in water_atoms:

                atom_name = atom[0]

                x = atom[1] + dx
                y = atom[2] + dy
                z = atom[3] + dz

                out.write(
                    "HETATM%5d  %-2s  HOH A%4d    %8.3f%8.3f%8.3f\n"
                    % (atom_id, atom_name, i + 1, x, y, z)
                )

                atom_id = atom_id + 1

            out.write("ENDMDL\n")

        out.close()

        print "Trajetoria H2O + Pt111 gerada"
        print OUTPUT_FILE

	load(OUTPUT_FILE)
        print "Trajetoria carregada no UnityMol"