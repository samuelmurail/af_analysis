"""Residue names and `pdb_cpp` selections of the model tokens."""

AA_RESNAMES = [
    "ALA",
    "ARG",
    "ASN",
    "ASP",
    "CYS",
    "GLU",
    "GLN",
    "GLY",
    "HIS",
    "ILE",
    "LEU",
    "LYS",
    "MET",
    "PHE",
    "PRO",
    "SER",
    "THR",
    "TRP",
    "TYR",
    "VAL",
]
NON_CANONICAL_RESNAMES = ["PTR"]
DNA_RESNAMES = ["DA", "DC", "DG", "DT", "A", "T", "G", "C", "U"]

PROTEIN_SEL = "resname " + " ".join(AA_RESNAMES + NON_CANONICAL_RESNAMES)
NA_SEL = "resname " + " ".join(DNA_RESNAMES)
TOKEN_SEL = f"({PROTEIN_SEL} and name CA) or ({NA_SEL} and name P) or ions or (not {PROTEIN_SEL} and not {NA_SEL} and noh)"
TOKEN_SEL_CB = f"name CB C3' or (resname GLY and name CA) or (not {PROTEIN_SEL} and not {NA_SEL} and noh)"
TOKEN_SEL_PDOCKQ = (
    f"({PROTEIN_SEL} and name CB) or (resname GLY and name CA) or ({NA_SEL} and name P)"
)
TOKEN_SEL_IPLDDT = f"({PROTEIN_SEL} and name CB) or (resname GLY and name CA) or ({NA_SEL} and name P)  or ions or (not {PROTEIN_SEL} and not {NA_SEL} and noh)"
# mpDockQ counts contacts between protein chains only.
TOKEN_SEL_MPDOCKQ = f"({PROTEIN_SEL} and name CB) or (resname GLY and name CA)"
# reactifpTM measures contacts between the Cbeta of the residues (the Calpha
# of a glycine) and the C1' of the nucleotides.
TOKEN_SEL_REACTIFPTM = (
    f"({PROTEIN_SEL} and name CB) or (resname GLY and name CA)"
    f" or ({NA_SEL} and name C1') or (not {PROTEIN_SEL} and not {NA_SEL} and noh)"
)
