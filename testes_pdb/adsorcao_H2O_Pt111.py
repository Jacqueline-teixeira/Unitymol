# adsorcao_H2O_Pt111.py
# Script para UnityMol (IronPython 2.7)
# Uso: execfile("adsorcao_H2O_Pt111.py")
# CORRECOES: sem dict multilinha, sem f-strings, sem numpy

import math
import os

# --- CONFIGURACOES ---
DATA_FILE = "/Users/acer_/Downloads/files/slab_H2O_min"
OUTPUT_DIR = "."
CUTOFF = 8.0
Z_SURFACE_CUTOFF = 19.0

# Parametros LJ em variaveis simples
# (IronPython 2.7 nao aceita dict multilinha com chaves de string)
EPS_PtO = 0.1024
SIG_PtO = 3.085
EPS_PtH = 0.0063
SIG_PtH = 2.640

# --- PARSER LAMMPS ---
def parse_lammps(filepath):
    box = {"xlo":0.0,"xhi":0.0,"ylo":0.0,"yhi":0.0,"zlo":0.0,"zhi":0.0}
    atoms = []
    section = None
    fh = open(filepath, "r")
    for line in fh:
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if "xlo xhi" in line:
            p = line.split()
            box["xlo"] = float(p[0])
            box["xhi"] = float(p[1])
        elif "ylo yhi" in line:
            p = line.split()
            box["ylo"] = float(p[0])
            box["yhi"] = float(p[1])
        elif "zlo zhi" in line:
            p = line.split()
            box["zlo"] = float(p[0])
            box["zhi"] = float(p[1])
        elif line == "Atoms # atomic" or line == "Atoms":
            section = "atoms"
        elif line in ("Velocities", "Bonds", "Masses"):
            section = line
        elif section == "atoms":
            p = line.split()
            if len(p) >= 5:
                atoms.append([int(p[0]), int(p[1]),
                               float(p[2]), float(p[3]), float(p[4])])
    fh.close()
    return box, atoms

# --- LENNARD-JONES com cutoff ---
def lj(r, eps, sig):
    if r < 0.5 or r >= CUTOFF:
        return 0.0
    sr6 = (sig / r) ** 6
    e_cut = 4.0 * eps * ((sig/CUTOFF)**12 - (sig/CUTOFF)**6)
    return 4.0 * eps * (sr6*sr6 - sr6) - e_cut

def dist3(a, b):
    dx = a[2] - b[2]
    dy = a[3] - b[3]
    dz = a[4] - b[4]
    return math.sqrt(dx*dx + dy*dy + dz*dz)

# --- ESCRITA PDB ---
def write_pdb(atoms, filepath, title):
    fh = open(filepath, "w")
    fh.write("REMARK %s\n" % title)
    for a in atoms:
        tp = a[1]
        if tp == 1:
            elem = "H"
            res  = "HOH"
            chain = "B"
        elif tp == 2:
            elem = "PT"
            res  = "PT "
            chain = "A"
        else:
            elem = "O"
            res  = "HOH"
            chain = "B"
        fh.write("HETATM%5d  %-3s %3s %1s%4d    %8.3f%8.3f%8.3f  1.00  0.00          %2s\n" % (
            a[0], elem, res, chain, a[0], a[2], a[3], a[4], elem))
    fh.write("END\n")
    fh.close()
    print("PDB salvo: %s (%d atomos)" % (filepath, len(atoms)))

# =============================================
# EXECUCAO PRINCIPAL
# =============================================
print("="*50)
print("UnityMol - Adsorcao H2O / Pt(111)")
print("="*50)

data_path = os.path.join(OUTPUT_DIR, DATA_FILE)
if not os.path.exists(data_path):
    data_path = DATA_FILE

if not os.path.exists(data_path):
    print("ERRO: arquivo nao encontrado -> %s" % data_path)
    print("Ajuste DATA_FILE no inicio do script.")
else:
    box, atoms = parse_lammps(data_path)
    lx = box["xhi"] - box["xlo"]
    ly = box["yhi"] - box["ylo"]
    lz = box["zhi"] - box["zlo"]
    print("Box: %.3f x %.3f x %.3f A" % (lx, ly, lz))

    pt_all  = [a for a in atoms if a[1] == 2]
    o_atoms = [a for a in atoms if a[1] == 3]
    h_atoms = [a for a in atoms if a[1] == 1]
    water   = o_atoms + h_atoms
    pt_surf = [a for a in pt_all if a[4] >= Z_SURFACE_CUTOFF]

    print("Pt total: %d  |  Pt superficie (z>=%.1f A): %d" % (len(pt_all), Z_SURFACE_CUTOFF, len(pt_surf)))
    print("O: %d  H: %d" % (len(o_atoms), len(h_atoms)))

    # Geometria H2O
    dOH1 = 0.0
    dOH2 = 0.0
    ang_HOH = 0.0
    z_O = 0.0
    if o_atoms and len(h_atoms) >= 2:
        O  = o_atoms[0]
        H1 = h_atoms[0]
        H2 = h_atoms[1]
        dOH1 = dist3(O, H1)
        dOH2 = dist3(O, H2)
        v1x = H1[2]-O[2]
        v1y = H1[3]-O[3]
        v1z = H1[4]-O[4]
        v2x = H2[2]-O[2]
        v2y = H2[3]-O[3]
        v2z = H2[4]-O[4]
        dot = v1x*v2x + v1y*v2y + v1z*v2z
        m1  = math.sqrt(v1x**2 + v1y**2 + v1z**2)
        m2  = math.sqrt(v2x**2 + v2y**2 + v2z**2)
        ang_HOH = math.degrees(math.acos(max(-1.0, min(1.0, dot/(m1*m2)))))
        z_O = O[4]
        print("\n--- Geometria H2O ---")
        print("d(O-H1)  = %.4f A" % dOH1)
        print("d(O-H2)  = %.4f A" % dOH2)
        print("Ang HOH  = %.2f graus" % ang_HOH)
        print("z(O)     = %.4f A" % z_O)

    # Pt mais proximo do O
    min_d = 999.0
    near_id = -1
    if pt_surf and o_atoms:
        for pt in pt_surf:
            d = dist3(pt, o_atoms[0])
            if d < min_d:
                min_d = d
                near_id = pt[0]
        print("Pt mais proximo do O: id=%d  d=%.4f A" % (near_id, min_d))

    # Energia LJ
    E_PtO = 0.0
    E_PtH = 0.0
    top5  = []
    for pt in pt_all:
        for o in o_atoms:
            r = dist3(pt, o)
            e = lj(r, EPS_PtO, SIG_PtO)
            E_PtO = E_PtO + e
            if abs(e) > 1e-6:
                top5.append(("Pt%d-O%d" % (pt[0], o[0]), r, e))
        for h in h_atoms:
            r = dist3(pt, h)
            e = lj(r, EPS_PtH, SIG_PtH)
            E_PtH = E_PtH + e
            if abs(e) > 1e-6:
                top5.append(("Pt%d-H%d" % (pt[0], h[0]), r, e))

    E_eV   = E_PtO + E_PtH
    E_kJ   = E_eV * 96.485
    E_kcal = E_eV * 23.061

    print("\n--- Energia de Adsorcao (LJ classico) ---")
    print("E(Pt-O) = %+.6f eV  (%+.3f kJ/mol)" % (E_PtO, E_PtO*96.485))
    print("E(Pt-H) = %+.6f eV  (%+.3f kJ/mol)" % (E_PtH, E_PtH*96.485))
    print("E_ads   = %+.6f eV" % E_eV)
    print("E_ads   = %+.4f kJ/mol" % E_kJ)
    print("E_ads   = %+.4f kcal/mol" % E_kcal)

    top5s = sorted(top5, key=lambda x: -abs(x[2]))
    print("\nTop 5 pares mais relevantes:")
    for item in top5s[:5]:
        print("  %s  r=%.3f A  E=%+.6f eV" % (item[0], item[1], item[2]))

    # Exporta PDBs
    full_pdb  = os.path.join(OUTPUT_DIR, "complexo_Pt111_H2O.pdb")
    slab_pdb  = os.path.join(OUTPUT_DIR, "slab_Pt111.pdb")
    water_pdb = os.path.join(OUTPUT_DIR, "H2O_isolada.pdb")
    print("\n--- Exportando PDBs ---")
    write_pdb(atoms,  full_pdb,  "Complexo Pt111+H2O")
    write_pdb(pt_all, slab_pdb,  "Slab Pt111")
    write_pdb(water,  water_pdb, "H2O isolada")

    # --- VISUALIZACAO NO UNITYMOL ---
    umol_ok = False
    try:
        load
        umol_ok = True
    except NameError:
        umol_ok = False

    if umol_ok:
        print("\n--- Carregando no UnityMol ---")
        try:
            deleteAll()
        except Exception:
            pass

        s_slab  = load(slab_pdb)
        s_water = load(water_pdb)
        nm_slab  = s_slab.name
        nm_water = s_water.name
        print("Slab  -> %s" % nm_slab)
        print("Water -> %s" % nm_water)

        # Slab Pt: VDW cinza para todas as camadas
        sel_slab_all = "all_%s" % nm_slab
        showSelection(sel_slab_all, "vdw")
        setRepSize(sel_slab_all, "vdw", 1.2)
        setColor(sel_slab_all, "vdw", "grey")

        # Camada superficial em prata (z > 19 A)
        sel_surf = select("%s and z > 19.0" % nm_slab, "pt_topo")
        showSelection("pt_topo", "vdw")
        setRepSize("pt_topo", "vdw", 1.35)
        setColor("pt_topo", "vdw", "silver")

        # Molecula H2O: HyperBalls
        sel_water_all = "all_%s" % nm_water
        showSelection(sel_water_all, "hb")
        setRepSize(sel_water_all, "hb", 0.45)

        # Cor por elemento
        sel_O = select("%s and name O"  % nm_water, "agua_O")
        sel_H = select("%s and name H"  % nm_water, "agua_H")
        showSelection("agua_O", "hb")
        setColor("agua_O", "hb", "red")
        showSelection("agua_H", "hb")
        setColor("agua_H", "hb", "white")

        # Camera na agua
        centerSelection(sel_water_all)

        print("Visualizacao pronta:")
        print("  Pt(111) cinza/prata (VDW) | H2O HyperBalls (O=red H=white)")
    else:
        print("\n[STANDALONE] Apenas calculo executado.")
        print("Para visualizar: execute dentro do console Python do UnityMol.")

    # Relatorio final
    print("\n" + "="*50)
    print("RELATORIO FINAL")
    print("="*50)
    print("Box       : %.3f x %.3f x %.3f A" % (lx, ly, lz))
    print("Atomos Pt : %d  (4 camadas Pt(111))" % len(pt_all))
    print("Atomos H2O: 3  (1 O + 2 H)")
    print("d(Pt-O)   : %.4f A  (Pt id=%d)" % (min_d, near_id))
    print("E_ads     : %+.6f eV" % E_eV)
    print("E_ads     : %+.4f kJ/mol" % E_kJ)
    print("E_ads     : %+.4f kcal/mol" % E_kcal)
    print("Metodo    : Lennard-Jones classico (Siepmann & Sprik 1995)")
    print("="*50)
