import math
import os
import __builtin__

DATA_FILE = r"C:\Users\acer_\Downloads\files\slab_H2O_min.data"

Z_SURF = 19.0
DIST_PT_PT = 2.85
TOL = 0.2

PDB_SITES = r"C:\Users\acer_\Downloads\files\sitios_Pt111.pdb"

def to_float(x):
    return __builtin__.float(x)

def dist_xyz(a, b):
    dx = a[2] - b[2]
    dy = a[3] - b[3]
    dz = a[4] - b[4]
    return math.sqrt(dx * dx + dy * dy + dz * dz)

def write_site_pdb(ontop_atoms, bridge_sites, filepath):
    f = open(filepath, "w")

    f.write("REMARK Sitios de adsorcao Pt111\n")
    f.write("REMARK X = ontop, B = bridge\n")

    atom_id = 1

    for a in ontop_atoms:
        x = a[2]
        y = a[3]
        z = a[4] + 0.45

        f.write(
            "HETATM%5d  X   OTP A%4d    %8.3f%8.3f%8.3f\n"
            % (atom_id, atom_id, x, y, z)
        )

        atom_id = atom_id + 1

    for b in bridge_sites:
        x = b[0]
        y = b[1]
        z = b[2] + 0.65

        f.write(
            "HETATM%5d  B   BRG B%4d    %8.3f%8.3f%8.3f\n"
            % (atom_id, atom_id, x, y, z)
        )

        atom_id = atom_id + 1

    f.write("END\n")
    f.close()


print "============================================"
print "Identificacao de sitios Pt111"
print "============================================"

if os.path.exists(DATA_FILE) == False:

    print "Arquivo nao encontrado:"
    print DATA_FILE

else:

    lista_pt = []

    f = open(DATA_FILE, "r")
    lines = f.readlines()
    f.close()

    start_atoms = False

    for line in lines:

        s = line.strip()

        if s == "Atoms" or s.startswith("Atoms"):
            start_atoms = True

        else:

            if start_atoms == True:

                if s == "":
                    pass

                else:

                    parts = s.split()

                    if len(parts) >= 5:

                        try:
                            atom_id = int(parts[0])
                            atom_type = int(parts[1])

                            if atom_type == 2:

                                x = to_float(parts[2])
                                y = to_float(parts[3])
                                z = to_float(parts[4])

                                lista_pt.append([atom_id, atom_type, x, y, z])

                        except Exception:
                            pass

    atoms_topo = []

    for a in lista_pt:

        if a[4] >= Z_SURF:
            atoms_topo.append(a)

    print "Atomos Pt totais: " + str(len(lista_pt))
    print "Atomos Pt superficie: " + str(len(atoms_topo))

    bridge_sites = []

    for i in range(len(atoms_topo)):

        for j in range(i + 1, len(atoms_topo)):

            d = dist_xyz(atoms_topo[i], atoms_topo[j])

            if abs(d - DIST_PT_PT) < TOL:

                mx = 0.5 * (atoms_topo[i][2] + atoms_topo[j][2])
                my = 0.5 * (atoms_topo[i][3] + atoms_topo[j][3])
                mz = 0.5 * (atoms_topo[i][4] + atoms_topo[j][4])

                bridge_sites.append([mx, my, mz])

    print "Sitios ontop identificados: " + str(len(atoms_topo))
    print "Sitios bridge identificados: " + str(len(bridge_sites))

    write_site_pdb(atoms_topo, bridge_sites, PDB_SITES)

    print "PDB de sitios salvo:"
    print PDB_SITES

    try:
        load(PDB_SITES)
        print "Sitios carregados no UnityMol"
    except Exception as e:
        print "Nao foi possivel carregar PDB de sitios"
        print str(e)

print "============================================"
print "Workflow concluido"
print "============================================"