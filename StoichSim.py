"""
stoichGUI2.py
Microbial Stoichiometry Simulator 
Author: ricardo portillo
Date: 2025-10-23 (updated)

- Uses Rittmann & McCarty tables

Run: python stoichGUI2.py
"""

import tkinter as tk
from tkinter import ttk, messagebox
import re
import fractions

# ----------------------------
# Helper parsing & math utils
# ----------------------------
_ELEMENT_MW = {'C':12.011, 'H':1.008, 'O':15.999, 'N':14.007, 'S':32.06}

def molar_mass_from_formula(formula: str):
    """
    Heuristic molar mass calc for formulas like C5H7O2N, CH3COO-, H2O, O2, etc.
    Charges are ignored.
    """
    f = formula.replace('+','').replace('-','')
    # find tokens like C5, H12, etc.
    tokens = re.findall(r'([A-Z][a-z]?)(\d*)', f)
    mass = 0.0
    for elem, num in tokens:
        if elem in _ELEMENT_MW:
            count = int(num) if num != '' else 1
            mass += _ELEMENT_MW[elem] * count
        else:
            # unknown element: skip (gives approximate result)
            pass
    return mass

def parse_coef_and_species(term: str):
    """Parse terms like '1/8CO2', '0.125O2', 'H+' into (coef:float, species:str)."""
    t = term.strip()
    # match fraction or decimal at start
    m = re.match(r'^([0-9]+(?:/[0-9]+)?(?:\.[0-9]+)?)?(.*)$', t)
    if not m:
        return 1.0, t
    coef_str, species = m.groups()
    if coef_str is None or coef_str == '':
        coef = 1.0
    else:
        if '/' in coef_str:
            n,d = coef_str.split('/')
            coef = float(n)/float(d)
        else:
            coef = float(coef_str)
    species = species.strip()
    # Normalizations
    species = species.replace('HCO−3', 'HCO3-').replace('NO−3','NO3-').replace('NO−2','NO2-').replace('NH+4','NH4+')
    species = species.replace('e-','e-')
    return coef, species

def split_terms(side: str):
    """Split side into terms by '+' after removing whitespace."""
    s = side.replace(' ','')
    if s == '':
        return []
    return s.split('+')

def parse_half_reaction(rx: str):
    """Parse 'left=right' into two dicts mapping species->coef (floats)."""
    s = rx.replace('−','-')
    if '=' in s:
        left, right = s.split('=',1)
    elif '>' in s:
        left, right = s.split('>',1)
    else:
        left, right = s, ''
    left_terms = split_terms(left)
    right_terms = split_terms(right)
    left_map = {}
    right_map = {}
    for t in left_terms:
        if t == '': continue
        coef, spec = parse_coef_and_species(t)
        left_map[spec] = left_map.get(spec,0.0) + coef
    for t in right_terms:
        if t == '': continue
        coef, spec = parse_coef_and_species(t)
        right_map[spec] = right_map.get(spec,0.0) + coef
    return left_map, right_map

def scale_map(m: dict, s: float):
    return {k: v*s for k,v in m.items()}

def add_maps(a: dict, b: dict):
    r = dict(a)
    for k,v in b.items():
        r[k] = r.get(k,0.0)+v
    return r

def cancel_like_terms(left: dict, right: dict, tol=1e-12):
    L = dict(left)
    R = dict(right)
    for species in list(set(list(L.keys())+list(R.keys()))):
        a = L.get(species,0.0)
        b = R.get(species,0.0)
        m = min(a,b)
        if m>0:
            L[species] = a-m
            R[species] = b-m
    L = {k: round(v,12) for k,v in L.items() if abs(v)>tol}
    R = {k: round(v,12) for k,v in R.items() if abs(v)>tol}
    return L,R

def coef_to_decimal_str(x: float, sig=6):
    """Format coefficient as decimal (not fraction). Remove trailing zeros."""
    s = f"{x:.{sig}f}"
    # trim trailing zeros & dot
    s = s.rstrip('0').rstrip('.')
    if s == '':
        s = '0'
    return s

def format_map_side(map_side: dict):
    """Return string '0.125O2 + 0.5H+ ...' sorting deterministically."""
    if not map_side:
        return "0"
    # sort so electrons, H+ and H2O are last
    def sort_key(k):
        if k in ('e-','e-'): return (3,k)
        if k == 'H+' : return (2,k)
        if 'H2O' in k: return (4,k)
        return (1,k)
    items = sorted(map_side.items(), key=lambda kv: sort_key(kv[0]))
    parts=[]
    for species,coef in items:
        coef_str = coef_to_decimal_str(coef, sig=6)
        parts.append(f"{coef_str}{species}")
    return " + ".join(parts)

# ----------------------------
# Tables (from user)
# ----------------------------
ACCEPTORS = {
    "Oxygen": {"reaction":"1/4O2+H++e-=1/2H2O", "dg_a": -78.72},
    "Fe(III)": {"reaction":"Fe3++e-=Fe2+", "dg_a": -74.27},
    "Nitrate": {"reaction":"1/5NO3-+65H++e-=110N2+35H2O", "dg_a": -72.20},
    "Sulfate": {"reaction":"1/8SO4--+19/16H++e-=1/16H2S+1/16HS-+1/2H2O", "dg_a": 20.85},
    "CO2": {"reaction":"1/8CO2+H++e-=1/8CH4+1/4H2O", "dg_a": 23.53}
}

N_SOURCES = {
    "Ammonium": {"reaction":"1/5CO2+1/20HCO3-+1/20NH4++H++e-=1/20C5H7O2N+9/20H2O","e_from_N":20},
    "Nitrate": {"reaction":"5/28CO2+1/28NO3-+29/28H++e-=1/28C5H7O2N+11/28H2O","e_from_N":28},
    "Nitrite": {"reaction":"5/26CO2+1/26NO2-+27/26H++e-=1/26C5H7O2N+10/26H2O","e_from_N":26},
    "Dinitrogen": {"reaction":"5/23CO2+1/46N2+H++e-=1/23C5H7O2N+8/23H2O","e_from_N": 23}
}

DONORS = {
    "Acetate":{"reaction":"1/8CO2+1/8HCO3-+H++e-=1/8CH3COO-+1/8H2O","dg_d":27.4},
    "Alanine":{"reaction":"1/6CO2+1/12HCO3-+1/12NH4++H++e-=1/12CH3CHNH2COOH+5/12H2O","dg_d":31.33},
    "Benzene":{"reaction":"1/5CO2+H++e-=1/30C6H6+6/15H2O","dg_d":28.34},
    "Benzoate":{"reaction":"1/5CO2+1/30HCO3-+H++e-=1/30C6H5COO-+13/30H2O","dg_d":27.34},
    "Butyrate":{"reaction":"3/20CO2+1/20HCO3-+H++e-=1/20CH3CH2CH2COO-+7/20H2O","dg_d":27.73},
    "Citrate":{"reaction":"1/6CO2+1/6HCO3-+H++e-=1/18(COO-)CH2COH(COO-)CH2COO-+4/9H2O","dg_d":33.09},
    "Ethanol":{"reaction":"1/6CO2+H++e-=1/12CH3CH2OH+1/4H2O","dg_d":31.16},
    "Formate":{"reaction":"1/2HCO3-+H++e-=1/2HCOO-+1/2H2O","dg_d":39.21},
    "Glucose":{"reaction":"1/4CO2+H++e-=1/24C6H12O6+1/4H2O","dg_d":40.95},
    "Glutamate":{"reaction":"1/6CO2+1/9HCO3-+1/18NH4++H++e-=1/18COOHCH2CH2CHNH2COO-+4/9H2O","dg_d":30.94},
    "Glycerol":{"reaction":"3/14CO2+H++e-=1/14CH2OHCHOHCH2OH+3/14H2O","dg_d":38.66},
    "Glycine":{"reaction":"1/6CO2+1/6HCO3-+1/6NH4++H++e-=1/6CH2NH2COOH+1/2H2O","dg_d":36.25},
    "Lactate":{"reaction":"1/6CO2+1/12HCO3-+H++e-=1/12CH3CHOHCOO-+1/3H2O","dg_d":32.29},
    "alpha-Lactose":{"reaction":"1/4CO2+H++e-=1/48C12H22O11+134/8H2O","dg_d":42.66},
    "Methane":{"reaction":"1/8CO2+H++e-=1/8CH4+1/4H2O","dg_d":23.52},
    "Methanol":{"reaction":"1/6CO2+H++e-=1/6CH3OH+1/6H2O","dg_d":36.84},
    "Palmitate":{"reaction":"15/92CO2+1/92HCO3-+H++e-=1/92CH3(CH2)14COO-+31/92H2O","dg_d":27.27},
    "Phenylalanine":{"reaction":"8/41CO2+1/41HCO3-+1/41NH4++H++e-=1/41C6H6CH2CHNH2COOH+17/41H2O","dg_d":29.68},
    "Propanol":{"reaction":"1/6CO2+H++e-=1/18CH3CH2CH2OH+5/18H2O","dg_d":29.95},
    "Propionate":{"reaction":"1/7CO2+1/14HCO3-+H++e-=1/14CH3CH2COO-+5/14H2O","dg_d":27.63},
    "Pyruvate":{"reaction":"1/5CO2+1/10HCO3-+H++e-=1/10CH3COCOO-+2/5H2O","dg_d":35.1},
    "Ribose":{"reaction":"1/4CO2+H++e-=1/20C5H10O5+1/4H2O","dg_d":41.31},
    "Succinate":{"reaction":"1/7CO2+1/7HCO3-+H++e-=1/14(CH2)2(COO-)2+3/7H2O","dg_d":29.1},
    "Toluene":{"reaction":"7/36CO2+H++e-=1/36C6H5CH3+7/18H2O","dg_d":27.85},
    "Hexadecane":{"reaction":"16/98CO2+H++e-=1/98C16H34+32/98H2O","dg_d":-13}
}

# ----------------------------
# Biomass & constants
# ----------------------------
BIOMASS_FORMULA = "C5H7O2N"
BIOMASS_MW = molar_mass_from_formula(BIOMASS_FORMULA)  # ~113 g/mol
DELTA_GP_BASE = 30.9
DELTA_GPC_FACTOR = 3.33  # deltaGpc = 3.33*(MW_biomass / e_from_N)

# ----------------------------
# Core calc functions (7-step)
# ----------------------------
def compute_deltaGp_autotroph(acceptor_key):
    """Autotroph formula: deltaGp = 30.9 - (-78.72)  (deltaGa is negative for O2 so result adds)"""
    deltaGa = ACCEPTORS[acceptor_key]['dg_a']
    return DELTA_GP_BASE - (deltaGa)  # note deltaGa may be negative

def compute_deltaGp_heterotroph(donor_key):
    """Heterotroph formula: deltaGp = 30.9 - (deltaGd) using table +Rd value"""
    deltaGd_table = DONORS[donor_key]['dg_d']
    return DELTA_GP_BASE - (deltaGd_table)

def compute_deltaGpc(n_key):
    e_from_N = N_SOURCES[n_key]['e_from_N']
    if not e_from_N:
        return None
    return DELTA_GPC_FACTOR * (BIOMASS_MW / float(e_from_N))

def compute_deltaGs(deltaGp, deltaGpc, epsilon):
    """deltaGs = (deltaGp / epsilon^n) + (deltaGpc / epsilon), n=+1 if deltaGp>=0 else -1"""
    if deltaGp is None or deltaGpc is None:
        return None, None
    n = 1 if deltaGp >= 0 else -1
    deltaGs = (deltaGp / (epsilon ** n)) + (deltaGpc / epsilon)
    return deltaGs, n

def compute_deltaGr(donor_key, acceptor_key):
    """deltaGr = deltaGd_used + deltaGa. We always use -Rd, so deltaGd_used = - (table dg_d)"""
    deltaGd_used = - DONORS[donor_key]['dg_d']  # negative because -Rd
    deltaGa = ACCEPTORS[acceptor_key]['dg_a']
    return deltaGd_used + deltaGa, deltaGd_used, deltaGa

def compute_A(deltaGs, epsilon, deltaGr):
    if deltaGr == 0:
        raise ZeroDivisionError("deltaGr is zero; cannot compute A")
    return - deltaGs / (epsilon * deltaGr)

def compute_Fs(A):
    return 1.0 / (1.0 + A)

def compute_Fe(Fs):
    return 1.0 - Fs

# ----------------------------
# Build overall reaction: R = -Rd + fe*Ra + fs*Rc
# ----------------------------
def build_overall(donor_key, acceptor_key, n_key, fe, fs):
    donor = DONORS[donor_key]
    acceptor = ACCEPTORS[acceptor_key]
    rc = N_SOURCES[n_key]

    # parse half reactions
    dL, dR = parse_half_reaction(donor['reaction'])
    aL, aR = parse_half_reaction(acceptor['reaction'])
    cL, cR = parse_half_reaction(rc['reaction'])

    # -Rd: invert donor reaction (swap left/right)
    negRd_left = dR  # left becomes original right
    negRd_right = dL

    # scale acceptor and rc
    fe_aL = scale_map(aL, fe)
    fe_aR = scale_map(aR, fe)
    fs_cL = scale_map(cL, fs)
    fs_cR = scale_map(cR, fs)

    # sum left and right
    left_total = {}
    right_total = {}
    left_total = add_maps(left_total, negRd_left)
    right_total = add_maps(right_total, negRd_right)
    left_total = add_maps(left_total, fe_aL)
    right_total = add_maps(right_total, fe_aR)
    left_total = add_maps(left_total, fs_cL)
    right_total = add_maps(right_total, fs_cR)

    # cancel like terms and return decimal coefficients
    Ls, Rs = cancel_like_terms(left_total, right_total)
    # ensure decimal formatting (internally they are floats)
    return Ls, Rs

# ----------------------------
# Yield and COD & species ratio
# ----------------------------
def compute_yield(Ls, Rs, donor_key):
    """
    mol biomass per mol donor = mol(C5H7O2N on product side) / mol(donor on reactant side)
    donor_species guessed from donor reaction product side originally (reduced form),
    but since we invert donor (negRd), donor species should appear on Ls.
    """
    donor_rxn = DONORS[donor_key]['reaction']
    dL, dR = parse_half_reaction(donor_rxn)
    # donor species likely in dR (reduced form)
    donor_candidates = [s for s in dR.keys() if 'C' in s or any(ch.isalpha() for ch in s)]
    donor_species = donor_candidates[0] if donor_candidates else None

    biom = Rs.get(BIOMASS_FORMULA, 0.0)
    donor_coef = Ls.get(donor_species, 0.0) if donor_species else 0.0

    if donor_coef == 0:
        return None, None, donor_species
    mol_biom_per_mol_donor = biom / donor_coef
    donor_mw = molar_mass_from_formula(donor_species) if donor_species else None
    g_biom_per_g_donor = None
    if donor_mw and donor_mw>0:
        g_biom_per_g_donor = (mol_biom_per_mol_donor * BIOMASS_MW) / donor_mw
    return mol_biom_per_mol_donor, g_biom_per_g_donor, donor_species

def compute_cod(Ls, donor_key):
    """Compute COD as mol O2 consumed per mol donor and g O2 per g donor if O2 present on left side."""
    mol_O2 = Ls.get('O2', 0.0)
    # determine donor species
    donor_rxn = DONORS[donor_key]['reaction']
    dL, dR = parse_half_reaction(donor_rxn)
    donor_candidates = [s for s in dR.keys() if 'C' in s or any(ch.isalpha() for ch in s)]
    donor_species = donor_candidates[0] if donor_candidates else None
    donor_coef = Ls.get(donor_species, 0.0) if donor_species else 0.0
    if donor_coef == 0 or mol_O2 == 0 or donor_species is None:
        return None, None, donor_species
    molO2_per_mol_donor = mol_O2 / donor_coef
    donor_mw = molar_mass_from_formula(donor_species)
    cod_gO2_per_g = (molO2_per_mol_donor * 32.0) / donor_mw
    return molO2_per_mol_donor, cod_gO2_per_g, donor_species

def grams_ratio_between_species(Ls, Rs, speciesA, speciesB):
    """Given simplified Ls and Rs, compute grams(speciesA)/grams(speciesB) using molar masses.
    We assume positive coefficients indicate presence; if species on left, it's reactant; if right, product.
    We'll compute mass per mol donor basis: find mol of A per mol donor and mol of B per mol donor, then convert to grams."""
    # choose donor basis: find first species that appears as organic donor on left
    # find donor species (try to infer)
    donor_species = None
    # find species on left that likely organic (contains C)
    for s in Ls.keys():
        if 'C' in s and s != 'CO2':
            donor_species = s
            break
    if donor_species is None:
        # try right
        for s in Rs.keys():
            if 'C' in s and s != 'CO2':
                donor_species = s
                break
    if donor_species is None:
        return None, "Cannot infer donor basis for ratio."

    # mol per mol donor: coefficient of A divided by coefficient of donor
    def get_coef(spec):
        return Ls.get(spec, 0.0) + Rs.get(spec, 0.0)  # species might be on either side after simplification

    donor_coef = get_coef(donor_species)
    if donor_coef == 0:
        return None, "Donor coefficient is zero or not found."

    coefA = get_coef(speciesA)
    coefB = get_coef(speciesB)
    # mol of A per mol donor:
    molA_per_mol_donor = coefA / donor_coef
    molB_per_mol_donor = coefB / donor_coef
    # grams
    mmA = molar_mass_from_formula(speciesA)
    mmB = molar_mass_from_formula(speciesB)
    if mmA == 0 or mmB == 0:
        return None, "Could not compute molar masses for one of the species."
    gA_per_gB = (molA_per_mol_donor * mmA) / (molB_per_mol_donor * mmB) if molB_per_mol_donor != 0 else None
    return (molA_per_mol_donor, molB_per_mol_donor, gA_per_gB), None

# ----------------------------
# GUI
# ----------------------------
class RetroStoichApp:
    def __init__(self, root):
        self.root = root
        root.title("Stoichiometry Simulator")
        root.configure(bg="#050515")
        # big frame
        self.frame = tk.Frame(root, bg="#050515")
        self.frame.pack(fill='both', expand=True, padx=12, pady=12)

        # top bar with neon heading
        self.header = tk.Label(self.frame, text="MICROBIAL STOICHIOMETRY SIMULATOR", bg="#050515",
                               fg="#39FFFC", font=("Courier",18,"bold"))
        self.header.grid(row=0, column=0, sticky='w', columnspan=4)

        # retro canvas graphic (neon grid + glowing cube)
        self.canvas = tk.Canvas(self.frame, width=420, height=120, bg="#02020A", highlightthickness=0)
        self.canvas.grid(row=1, column=0, rowspan=3, padx=(0,16))
        self.draw_retro_graphic()

        # controls
        tk.Label(self.frame, text="Microbe type:", bg="#050515", fg="#7CFFBE", font=("Courier",10)).grid(row=1, column=1, sticky='w')
        self.microbe_var = tk.StringVar(value="Heterotroph")
        tk.Radiobutton(self.frame, text="Heterotroph", variable=self.microbe_var, value="Heterotroph",
                       bg="#050515", fg="#B0FFD3", font=("Courier",10), selectcolor="#050515", activebackground="#050515").grid(row=1, column=2, sticky='w')
        tk.Radiobutton(self.frame, text="Autotroph", variable=self.microbe_var, value="Autotroph",
                       bg="#050515", fg="#B0FFD3", font=("Courier",10), selectcolor="#050515", activebackground="#050515").grid(row=1, column=3, sticky='w')

        # epsilon
        tk.Label(self.frame, text="ε (efficiency):", bg="#050515", fg="#7CFFBE", font=("Courier",10)).grid(row=2, column=1, sticky='w')
        self.eps_var = tk.DoubleVar(value=0.60)
        tk.Entry(self.frame, textvariable=self.eps_var, width=8, bg="#0B0B1A", fg="#7CFFBE", insertbackground="#7CFFBE",
                 font=("Courier",10)).grid(row=2, column=2, sticky='w')

        # acceptor
        tk.Label(self.frame, text="Electron Acceptor:", bg="#050515", fg="#7CFFBE", font=("Courier",10)).grid(row=3, column=1, sticky='w')
        self.acceptor_cb = ttk.Combobox(self.frame, values=list(ACCEPTORS.keys()), state='readonly', width=20)
        self.acceptor_cb.grid(row=3, column=2, sticky='w')
        self.acceptor_cb.current(0)

        # nitrogen source
        tk.Label(self.frame, text="Nitrogen Source:", bg="#050515", fg="#7CFFBE", font=("Courier",10)).grid(row=4, column=1, sticky='w')
        self.n_cb = ttk.Combobox(self.frame, values=list(N_SOURCES.keys()), state='readonly', width=20)
        self.n_cb.grid(row=4, column=2, sticky='w')
        self.n_cb.current(0)

        # donor
        tk.Label(self.frame, text="Electron Donor:", bg="#050515", fg="#7CFFBE", font=("Courier",10)).grid(row=5, column=1, sticky='w')
        self.d_cb = ttk.Combobox(self.frame, values=list(DONORS.keys()), state='readonly', width=28)
        self.d_cb.grid(row=5, column=2, sticky='w')
        self.d_cb.current(0)

        # compute button
        self.compute_btn = tk.Button(self.frame, text="COMPUTE STOICHIOMETRY", command=self.compute_clicked,
                                     bg="#0FF0E0", fg="#001122", font=("Courier",11,"bold"), relief='raised')
        self.compute_btn.grid(row=6, column=1, columnspan=2, pady=(8,8))

        # outputs text
        self.output = tk.Text(self.frame, width=100, height=20, bg="#010113", fg="#7CFFBE", insertbackground="#7CFFBE",
                              font=("Courier",10))
        self.output.grid(row=7, column=0, columnspan=4, pady=(8,0))

        # species ratio picker
        tk.Label(self.frame, text="Yield ratio (g A / g B):", bg="#050515", fg="#7CFFBE", font=("Courier",10)).grid(row=8, column=0, sticky='w', pady=(8,0))
        self.speciesA_cb = ttk.Combobox(self.frame, values=[], state='readonly', width=28)
        self.speciesA_cb.grid(row=8, column=1, sticky='w', pady=(8,0))
        self.speciesB_cb = ttk.Combobox(self.frame, values=[], state='readonly', width=28)
        self.speciesB_cb.grid(row=8, column=2, sticky='w', pady=(8,0))
        self.ratio_btn = tk.Button(self.frame, text="COMPUTE RATIO", command=self.compute_ratio, bg="#39FFFC", fg="#001122", font=("Courier",9,"bold"))
        self.ratio_btn.grid(row=8, column=3, sticky='w', padx=(8,0), pady=(8,0))

        # store last simplified maps
        self.last_Ls = {}
        self.last_Rs = {}

        # initial guidance
        self.output.insert('end', "Simulator ready. Choose microbe type, ε, acceptor, N-source, donor, then click COMPUTE STOICHIOMETRY\n")
        self.output.configure(state='disabled')

    def draw_retro_graphic(self):
        c = self.canvas
        w = int(c['width']); h=int(c['height'])
        # draw perspective grid
        for i in range(0,22):
            x = i * (w/22)
            c.create_line(x, h, w/2 + (x - w/2)*0.2, h*0.45, fill="#0033FF", width=1)
        for j in range(0,10):
            y = h - j*(h/10)
            c.create_line(0,y,w,y, fill="#002244", width=1)
        # draw glowing cube (simple)
        cx, cy = w*0.75, h*0.35
        c.create_text(cx, cy, text="by ricardo", fill="#39FFFC", font=("Courier",14,"bold"))

    def write_output(self, text):
        self.output.configure(state='normal')
        self.output.delete('1.0','end')
        self.output.insert('end', text)
        self.output.configure(state='disabled')

    def compute_clicked(self):
        try:
            epsilon = float(self.eps_var.get())
        except Exception:
            messagebox.showerror("Input error", "Enter a numeric ε (epsilon).")
            return
        microbe_type = self.microbe_var.get()
        acceptor = self.acceptor_cb.get()
        nsrc = self.n_cb.get()
        donor = self.d_cb.get()

        # ΔGp selection
        if microbe_type == "Autotroph":
            deltaGp = compute_deltaGp_autotroph(acceptor)
        else:
            deltaGp = compute_deltaGp_heterotroph(donor)

        # deltaGpc
        deltaGpc = compute_deltaGpc(nsrc)
        if deltaGpc is None:
            # warn but continue; some N sources (N2) have no e_from_N in table
            messagebox.showwarning("Missing data", f"e-eq from N not provided for {nsrc}. ΔGpc cannot be computed; Fs/Fe may be invalid.")

        # deltaGs
        deltaGs, n_sign = compute_deltaGs(deltaGp, deltaGpc, epsilon)
        # deltaGr: uses inverted donor ΔG (negative) because -Rd used
        deltaGr, deltaGd_used, deltaGa = compute_deltaGr(donor, acceptor)

        # compute A, Fs, Fe
        try:
            A = compute_A(deltaGs, epsilon, deltaGr)
        except Exception as e:
            messagebox.showerror("Math error", f"Could not compute A: {e}")
            return
        Fs = compute_Fs(A)
        Fe = compute_Fe(Fs)

        # Build overall R
        Ls, Rs = build_overall(donor, acceptor, nsrc, Fe, Fs)
        self.last_Ls = Ls; self.last_Rs = Rs

        # Compute yield & COD
        mol_biom_per_mol_donor, g_biom_per_g_donor, donor_species = compute_yield(Ls, Rs, donor)
        cod_info = compute_cod(Ls, donor)

        # Prepare species dropdown lists for ratio computation
        species_list = sorted(list(set(list(Ls.keys())+list(Rs.keys()))))
        if not species_list:
            species_list = ['C5H7O2N','CO2','H2O','O2','H+','e-']
        self.speciesA_cb['values'] = species_list
        self.speciesB_cb['values'] = species_list
        if species_list:
            self.speciesA_cb.set(species_list[0])
            self.speciesB_cb.set(species_list[-1])

        # Build output text (Inputs & Table Values section shows -Rd and negative ΔGd)
        out=[]
        out.append("=== Inputs & Table Values (donor shown as -Rd, ΔGd inverted) ===")
        out.append(f"Microbe type: {microbe_type}")
        out.append(f"ε (epsilon): {epsilon}")
        out.append("")
        # Acceptor
        out.append(f"Acceptor ({acceptor}): Ra = {ACCEPTORS[acceptor]['reaction']}   ΔG'a = {ACCEPTORS[acceptor]['dg_a']} kJ")
        # Nitrogen
        out.append(f"N-source ({nsrc}): Rc = {N_SOURCES[nsrc]['reaction']}   e-eq from N = {N_SOURCES[nsrc]['e_from_N']}")
        # Donor: show -Rd by swapping sides and marking deltaGd negative
        donor_rx = DONORS[donor]['reaction']
        dL,dR = parse_half_reaction(donor_rx)
        # Show negative Rd: swap L/R
        negRd_str = f"{format_map_side(dR)} = {format_map_side(dL)}"
        out.append(f"Donor (used as -Rd): -Rd = {negRd_str}")
        out.append(f"Table +Rd ΔG'd = {DONORS[donor]['dg_d']} kJ  -> used ΔGd (for -Rd) = {-DONORS[donor]['dg_d']:.6f} kJ")
        out.append("")

        out.append("=== Fs / Fe Calculation ===")
        out.append(f"Step 1: ΔGp  = {deltaGp:.6f}  kJ")
        if deltaGpc is not None:
            out.append(f"Step 2: ΔGpc = {deltaGpc:.6f}  kJ")
        else:
            out.append("Step 2: ΔGpc = (not available for this N-source)")
        out.append(f"Step 3: ΔGs = (ΔGp / ε^n) + (ΔGpc / ε)  where n = +1 if ΔGp>=0 else -1; n = {n_sign}")
        out.append(f"        ΔGs = {deltaGs:.6f} kJ")
        out.append(f"Step 4: ΔGr = ΔGd_used + ΔGa = ({deltaGd_used:.6f}) + ({deltaGa:.6f}) = {deltaGr:.6f} kJ")
        out.append(f"Step 5: A = -ΔGs / (ε * ΔGr) = {A:.6f}")
        out.append(f"Step 6: Fs = 1 / (1 + A) = {Fs:.6f}")
        out.append(f"Step 7: Fe = 1 - Fs = {Fe:.6f}")
        out.append("")

        out.append("=== Overall reaction (R = -Rd + fe*Ra + fs*Rc) ===")
        out.append("Left:  " + format_map_side(Ls))
        out.append("Right: " + format_map_side(Rs))
        out.append("")

        out.append("=== Yield & COD ===")
        if mol_biom_per_mol_donor is not None:
            out.append(f"Mol biomass (C5H7O2N) produced per mol donor consumed = {mol_biom_per_mol_donor:.6e} mol")
            if g_biom_per_g_donor is not None:
                out.append(f"g biomass per g donor (approx) = {g_biom_per_g_donor:.6f} g biomass / g donor (donor species: {donor_species})")
        else:
            out.append("Could not compute biomass per mol donor (donor coefficient missing).")
        if cod_info is not None:
            molO2_per_mol_donor, cod_gO2_per_g, donor_species = cod_info
            out.append(f"Mol O2 consumed per mol donor = {molO2_per_mol_donor:.6f} mol O2 / mol donor")
            out.append(f"COD ≈ {cod_gO2_per_g:.6f} g O2 / g donor")
        else:
            out.append("COD could not be computed (O2 not present on left or donor mw unknown).")

        
        self.write_output("\n".join(out))

    def compute_ratio(self):
        A = self.speciesA_cb.get()
        B = self.speciesB_cb.get()
        if not A or not B:
            messagebox.showerror("Selection error", "Pick both species A and B from the dropdowns.")
            return
        if not self.last_Ls and not self.last_Rs:
            messagebox.showerror("No reaction", "Compute the stoichiometry first before computing ratios.")
            return
        res, err = grams_ratio_between_species(self.last_Ls, self.last_Rs, A, B)
        if err:
            messagebox.showerror("Ratio error", err)
            return
        molA, molB, gAratio = res
        text = self.output.get('1.0','end')
        text += f"\n=== Ratio Result ===\nMol {A} per mol donor = {molA:.6f}\nMol {B} per mol donor = {molB:.6f}\n"
        if gAratio is None:
            text += "g A / g B = undefined (zero denominator)\n"
        else:
            text += f"g {A} per g {B} = {gAratio:.6f}\n"
        self.write_output(text)

# ----------------------------
# Run
# ----------------------------
if __name__ == "__main__":
    root = tk.Tk()
    root.geometry("980x800")
    app = RetroStoichApp(root)
    root.mainloop()