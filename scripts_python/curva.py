import math
import os
import __builtin__

OUT_DIR = r"C:\Users\acer_\Downloads\files"
OUTPUT_PDB = os.path.join(OUT_DIR, "trajetoria_curva_simples.pdb")

N_POINTS = 30

X0 = 0.0
Y0 = 0.0
Z0 = 30.0

XF = 4.0
YF = 2.0
ZF = 20.0

CURVE = 3.0

f = open(OUTPUT_PDB, "w")

for i in range(N_POINTS):

    t = __builtin__.float(i) / __builtin__.float(N_POINTS - 1)

    x = X0 + t * (XF - X0)
    y = Y0 + t * (YF - Y0)
    z = Z0 + t * (ZF - Z0)

    y = y + CURVE * math.sin(math.pi * t)

    f.write(
        "HETATM%5d  Ne  TRJ A%4d    %8.3f%8.3f%8.3f\n"
        % (i + 1, i + 1, x, y, z)
    )

f.write("END\n")
f.close()

print "Trajetoria curva salva:"
print OUTPUT_PDB

try:
    load(OUTPUT_PDB)
    print "Trajetoria carregada no UnityMol"
except Exception as e:
    print "Erro ao carregar trajetoria"
    print str(e)

try:
    select("trajetoria_curva_simples", "traj_curva")
    showSelection("traj_curva", "hb")
    setRepSize("traj_curva", "hb", 0.35)
    centerSelection("traj_curva")
    print "Trajetoria exibida"
except Exception as e:
    print "Erro na visualizacao"
    print str(e)