import math
import os
import __builtin__

PDB_SURFACE  = r"C:\Users\acer_\Downloads\StandaloneWindows64\StandaloneWindows64\slab_Pt111.pdb"
PDB_MOLECULE = r"C:\Users\acer_\Downloads\StandaloneWindows64\StandaloneWindows64\H2O_isolada.pdb"

OUTPUT_DIR = r"C:\Users\acer_\Downloads\StandaloneWindows64\StandaloneWindows64"

CUTOFF = 8.0
Z_SURFACE_CUTOFF = 19.0

EPS_PtO = 0.1024
SIG_PtO = 3.085
EPS_PtH = 0.0063
SIG_PtH = 2.640


def to_float(x):
    return __builtin__.float(x)


def elem_to_type(e):
    e = e.upper()
    if e == "H":
        return 1
    if e == "PT":
        return 2
    if e == "O":
        return 3
    return 0


def lj_energy(r, eps, sig):
    result = 0.0

    if r >= 0.5 and r < CUTOFF:
        sr6 = (sig / r) ** 6
        e_cut = 4.0 * eps * ((sig / CUTOFF) ** 12 - (sig / CUTOFF) ** 6)
        result = 4.0 * eps * (sr6 * sr6 - sr6) - e_cut

    return result


def dist3(a, b):
    dx = a[2] - b[2]
    dy = a[3] - b[3]
    dz = a[4] - b[4]
    return math.sqrt(dx * dx + dy * dy + dz * dz)


def parse_pdb(filepath):
    atoms = []
    counter = 0

    f = open(filepath, "r")
    lines = f.readlines()
    f.close()

    for line in lines:

        if line[0:4] == "ATOM" or line[0:6] == "HETATM":

            parts = line.split()

            counter = counter + 1

            atom_id = counter
            atom_name = parts[2].upper()

            if atom_name == "PT":
                elem = "PT"
            elif atom_name == "O":
                elem = "O"
            elif atom_name == "H":
                elem = "H"
            else:
                elem = atom_name[0]

            try:
                x = to_float(parts[6])
                y = to_float(parts[7])
                z = to_float(parts[8])

                tipo = elem_to_type(elem)

                atoms.append([atom_id, tipo, x, y, z, elem])

            except Exception:
                pass

    return atoms


def write_pdb(atoms, filepath, title):
    f = open(filepath, "w")

    f.write("REMARK " + title + "\n")

    for a in atoms:
        atom_id = a[0]
        x = a[2]
        y = a[3]
        z = a[4]
        elem = a[5]

        f.write(
            "HETATM%5d  %-2s  MOL A%4d    %8.3f%8.3f%8.3f\n"
            % (atom_id, elem, atom_id, x, y, z)
        )

    f.write("END\n")
    f.close()


print "=============================================="
print "Adsorcao H2O / Pt111 - UnityMol IronPython"
print "=============================================="

print "Lendo superficie"
print PDB_SURFACE

print "Lendo molecula"
print PDB_MOLECULE

surf_atoms = parse_pdb(PDB_SURFACE)
mol_atoms = parse_pdb(PDB_MOLECULE)

print "Atomos superficie: " + str(len(surf_atoms))
print "Atomos molecula: " + str(len(mol_atoms))

pt_all = []
pt_surf = []
o_atoms = []
h_atoms = []

for a in surf_atoms:
    if a[1] == 2:
        pt_all.append(a)

        if a[4] >= Z_SURFACE_CUTOFF:
            pt_surf.append(a)

for a in mol_atoms:
    if a[1] == 3:
        o_atoms.append(a)

    if a[1] == 1:
        h_atoms.append(a)

print "Pt total: " + str(len(pt_all))
print "Pt superficie: " + str(len(pt_surf))
print "O: " + str(len(o_atoms))
print "H: " + str(len(h_atoms))

if len(o_atoms) > 0 and len(h_atoms) >= 2:

    O = o_atoms[0]
    H1 = h_atoms[0]
    H2 = h_atoms[1]

    dOH1 = dist3(O, H1)
    dOH2 = dist3(O, H2)

    v1x = H1[2] - O[2]
    v1y = H1[3] - O[3]
    v1z = H1[4] - O[4]

    v2x = H2[2] - O[2]
    v2y = H2[3] - O[3]
    v2z = H2[4] - O[4]

    dot = v1x * v2x + v1y * v2y + v1z * v2z

    m1 = math.sqrt(v1x * v1x + v1y * v1y + v1z * v1z)
    m2 = math.sqrt(v2x * v2x + v2y * v2y + v2z * v2z)

    cosval = dot / (m1 * m2)

    if cosval > 1.0:
        cosval = 1.0

    if cosval < -1.0:
        cosval = -1.0

    ang_HOH = math.degrees(math.acos(cosval))

    print " "
    print "--- Geometria H2O ---"
    print "d(O-H1) = %.4f A" % dOH1
    print "d(O-H2) = %.4f A" % dOH2
    print "HOH = %.2f graus" % ang_HOH
    print "z(O) = %.4f A" % O[4]

if len(pt_surf) > 0 and len(o_atoms) > 0:

    min_d = 999.0
    near_id = -1

    for pt in pt_surf:
        d = dist3(pt, o_atoms[0])

        if d < min_d:
            min_d = d
            near_id = pt[0]

    print "Pt mais proximo: id=" + str(near_id) + " d=%.4f A" % min_d

E_PtO = 0.0
E_PtH = 0.0

for pt in pt_all:

    for o in o_atoms:
        r = dist3(pt, o)
        e = lj_energy(r, EPS_PtO, SIG_PtO)
        E_PtO = E_PtO + e

    for h in h_atoms:
        r = dist3(pt, h)
        e = lj_energy(r, EPS_PtH, SIG_PtH)
        E_PtH = E_PtH + e

E_eV = E_PtO + E_PtH
E_kJ = E_eV * 96.485
E_kcal = E_eV * 23.061

print " "
print "--- Energia de Adsorcao ---"
print "E(Pt-O) = %+.6f eV" % E_PtO
print "E(Pt-H) = %+.6f eV" % E_PtH
print "E_ads = %+.6f eV" % E_eV
print "E_ads = %+.4f kJ/mol" % E_kJ
print "E_ads = %+.4f kcal/mol" % E_kcal

merged = []

for a in surf_atoms:
    merged.append([a[0], a[1], a[2], a[3], a[4], a[5]])

offset = len(surf_atoms)

for a in mol_atoms:
    merged.append([a[0] + offset, a[1], a[2], a[3], a[4], a[5]])

complex_pdb = os.path.join(OUTPUT_DIR, "complexo_merged.pdb")

write_pdb(merged, complex_pdb, "Complexo H2O Pt111")

print " "
print "PDB merged salvo:"
print complex_pdb

load(complex_pdb)

print "Complexo carregado no UnityMol"