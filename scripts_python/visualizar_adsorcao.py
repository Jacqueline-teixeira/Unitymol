import os
import math
import __builtin__

BASE_DIR = r"C:\Users\acer_\Downloads\StandaloneWindows64\StandaloneWindows64"

PDB_SURFACE = os.path.join(BASE_DIR, "slab_Pt111.pdb")
PDB_WATER = os.path.join(BASE_DIR, "H2O_isolada.pdb")

NAME_SURFACE = "slab_Pt111"
NAME_WATER = "H2O_isolada"


def to_float(x):
    return __builtin__.float(x)


def parse_pdb_atoms(filepath):
    atoms = []

    f = open(filepath, "r")
    lines = f.readlines()
    f.close()

    counter = 0

    for line in lines:

        if line[0:4] == "ATOM" or line[0:6] == "HETATM":

            parts = line.split()
            counter = counter + 1

            serial = counter
            name = parts[2].upper()

            if name == "PT":
                elem = "PT"
            elif name == "O":
                elem = "O"
            elif name == "H":
                elem = "H"
            else:
                elem = name[0]

            try:
                x = to_float(parts[6])
                y = to_float(parts[7])
                z = to_float(parts[8])

                atoms.append([serial, name, elem, x, y, z])

            except Exception:
                pass

    return atoms


def dist3(a, b):
    dx = a[3] - b[3]
    dy = a[4] - b[4]
    dz = a[5] - b[5]

    return math.sqrt(dx * dx + dy * dy + dz * dz)


print "============================================================"
print "UnityMol - Visualizacao H2O / Pt111"
print "============================================================"

if os.path.exists(PDB_SURFACE):
    print "OK: slab_Pt111.pdb encontrado"
else:
    print "ERRO: slab_Pt111.pdb nao encontrado"

if os.path.exists(PDB_WATER):
    print "OK: H2O_isolada.pdb encontrado"
else:
    print "ERRO: H2O_isolada.pdb nao encontrado"


print " "
print "--- Lendo geometria ---"

surf_atoms = parse_pdb_atoms(PDB_SURFACE)
water_atoms = parse_pdb_atoms(PDB_WATER)

pt_atoms = []
o_atoms = []
h_atoms = []

for a in surf_atoms:
    if a[2] == "PT":
        pt_atoms.append(a)

for a in water_atoms:
    if a[2] == "O":
        o_atoms.append(a)

    if a[2] == "H":
        h_atoms.append(a)

print "Atomos Pt: " + str(len(pt_atoms))
print "Atomos O: " + str(len(o_atoms))
print "Atomos H: " + str(len(h_atoms))


print " "
print "--- Medicao Pt-O ---"

min_d = 999.0
near_pt = -1
near_o = -1

if len(pt_atoms) > 0 and len(o_atoms) > 0:

    for pt in pt_atoms:

        for o in o_atoms:

            d = dist3(pt, o)

            if d < min_d:

                min_d = d
                near_pt = pt[0]
                near_o = o[0]

    print "Menor distancia Pt-O = %.4f A" % min_d
    print "Pt serial = " + str(near_pt)
    print "O serial = " + str(near_o)

else:

    print "Nao foi possivel medir Pt-O"


print " "
print "--- Medicao H2O ---"

if len(o_atoms) > 0 and len(h_atoms) >= 2:

    O = o_atoms[0]
    H1 = h_atoms[0]
    H2 = h_atoms[1]

    dOH1 = dist3(O, H1)
    dOH2 = dist3(O, H2)

    v1x = H1[3] - O[3]
    v1y = H1[4] - O[4]
    v1z = H1[5] - O[5]

    v2x = H2[3] - O[3]
    v2y = H2[4] - O[4]
    v2z = H2[5] - O[5]

    dot = v1x * v2x + v1y * v2y + v1z * v2z

    m1 = math.sqrt(v1x * v1x + v1y * v1y + v1z * v1z)
    m2 = math.sqrt(v2x * v2x + v2y * v2y + v2z * v2z)

    cosval = dot / (m1 * m2)

    if cosval > 1.0:
        cosval = 1.0

    if cosval < -1.0:
        cosval = -1.0

    angle = math.degrees(math.acos(cosval))

    print "d(O-H1) = %.4f A" % dOH1
    print "d(O-H2) = %.4f A" % dOH2
    print "Angulo HOH = %.2f graus" % angle

else:

    print "Nao foi possivel medir H2O"


print " "
print "--- Carregando PDBs no UnityMol ---"

try:
    load(PDB_SURFACE)
    print "Pt111 carregado"
except Exception as e:
    print "ERRO ao carregar Pt111"
    print str(e)

try:
    load(PDB_WATER)
    print "H2O carregada"
except Exception as e:
    print "ERRO ao carregar H2O"
    print str(e)


print " "
print "--- Configurando visualizacao ---"

try:
    select(NAME_SURFACE, "pt_all")
    showSelection("pt_all", "hb")
    setRepSize("pt_all", "hb", 1.2)
    print "Pt111 mostrado em HyperBalls"
except Exception as e:
    print "AVISO Pt111"
    print str(e)


try:
    select(NAME_WATER, "agua_all")
    showSelection("agua_all", "hb")
    setRepSize("agua_all", "hb", 0.45)
    print "H2O mostrada em HyperBalls"
except Exception as e:
    print "AVISO H2O"
    print str(e)


try:
    select(NAME_WATER + " and name O", "agua_O")
    showSelection("agua_O", "hb")
    setRepSize("agua_O", "hb", 0.65)
    print "Oxigenio mostrado"
except Exception as e:
    print "AVISO O"
    print str(e)


try:
    select(NAME_WATER + " and name H", "agua_H")
    showSelection("agua_H", "hb")
    setRepSize("agua_H", "hb", 0.30)
    print "Hidrogenios mostrados"
except Exception as e:
    print "AVISO H"
    print str(e)


try:
    centerSelection("agua_all")
    print "Camera centralizada na H2O"
except Exception as e:
    print "AVISO camera"
    print str(e)


print " "
print "============================================================"
print "VISUALIZACAO PRONTA"
print "============================================================"
print "Pt111: HyperBalls"
print "H2O: HyperBalls"
print "E_ads = -36.17 kJ/mol = -0.3748 eV"

if min_d < 999.0:
    print "d(Pt-O) = %.4f A" % min_d
else:
    print "d(Pt-O) indisponivel"

print "============================================================"