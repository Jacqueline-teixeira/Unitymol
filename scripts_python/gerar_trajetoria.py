from math import sin
from math import pi

PDB_FILE = r"C:\Users\acer_\Downloads\StandaloneWindows64\StandaloneWindows64\complexo_Pt111_H2O.pdb"

OUTPUT_FILE = r"C:\Users\acer_\Downloads\StandaloneWindows64\StandaloneWindows64\trajetoria_mep.pdb"

N_IMAGES = 30

CURVE_Y = 1.5

FINAL_Z = 20.0

x0 = 0.0
y0 = 0.0
z0 = 0.0

found_O = False

with open(PDB_FILE, "r") as f:

    lines = f.readlines()

for line in lines:

    if line.startswith("ATOM") or line.startswith("HETATM"):

        atom_name = line[12:16].strip()

        if atom_name == "O":

            x0 = float(line[30:38])
            y0 = float(line[38:46])
            z0 = float(line[46:54])

            found_O = True

            break

if not found_O:

    print("Oxigenio nao encontrado")
    quit()

xf = x0 + 2.0
yf = y0 + 1.0
zf = FINAL_Z

path_points = []

for i in range(N_IMAGES):

    t = i / float(N_IMAGES - 1)

    x = x0 + t * (xf - x0)
    y = y0 + t * (yf - y0)
    z = z0 + t * (zf - z0)

    curve = sin(pi * t)

    y += CURVE_Y * curve

    path_points.append([x, y, z])

with open(OUTPUT_FILE, "w") as out:

    atom_id = 1

    for i, p in enumerate(path_points):

        x = p[0]
        y = p[1]
        z = p[2]

        out.write("MODEL %8d\n" % (i + 1))

        out.write(
            "HETATM%5d  O   MEP A%4d    %8.3f%8.3f%8.3f\n"
            % (atom_id, i + 1, x, y, z)
        )

        out.write("ENDMDL\n")

        atom_id += 1

print("Trajetoria gerada:")
print(OUTPUT_FILE)