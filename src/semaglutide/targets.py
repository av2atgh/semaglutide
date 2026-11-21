"""Reference structures for the GLP-1R binding assays.

Two independent reference sites are used:

site "A"  the orthosteric peptide site engaged by semaglutide (ECD + TMD core),
site "B"  the non-peptide agonist pocket engaged by the Lilly oral agonist
          orforglipron (LY3502970) and by danuglipron (PF-06882961).

Chain and ligand identifiers are filled in from the downloaded files by
``scripts/00_fetch_structures.py`` (written to data/structures/inventory.json);
the values here are the ones that file reported and are asserted at load time.
"""

from dataclasses import dataclass, field


@dataclass(frozen=True)
class Target:
    pdb: str
    name: str
    site: str  # "A" peptide orthosteric, "B" non-peptide pocket, "-" control
    receptor_chain: str
    ref_ligand: str  # comp_id of a small molecule, or "chain:X" for a peptide
    resolution: float
    note: str = ""
    keep_chains: tuple = field(default_factory=tuple)


# --- primary references -----------------------------------------------------
SEMAGLUTIDE_FULL = Target(
    pdb="7KI0",
    name="GLP-1R / semaglutide / Gs (cryo-EM)",
    site="A",
    receptor_chain="R",
    ref_ligand="chain:P+WF1",
    resolution=2.5,
    note="full-length receptor; defines the complete semaglutide epitope. "
         "WF1 is the AEEA-AEEA part of the C18-diacid side chain, so the "
         "ligand is chain P plus that component.",
)

SEMAGLUTIDE_ECD = Target(
    pdb="4ZGM",
    name="GLP-1R ECD / semaglutide backbone (X-ray)",
    site="A",
    receptor_chain="A",
    ref_ligand="chain:B",
    resolution=1.8,
    note="highest-resolution view of the semaglutide C-terminal helix epitope",
)

ORFORGLIPRON = Target(
    pdb="6XOX",
    name="GLP-1R / LY3502970 (orforglipron) / Gs (cryo-EM)",
    site="B",
    receptor_chain="R",
    ref_ligand="V6G",
    resolution=3.1,
    note="Lilly oral non-peptide agonist, MW 883 (comp V6G); reference for assay B",
)

DANUGLIPRON = Target(
    pdb="6X1A",
    name="GLP-1R / PF-06882961 (danuglipron) (cryo-EM)",
    site="B",
    receptor_chain="R",
    ref_ligand="UK4",
    resolution=2.5,
    note="second non-peptide chemotype, MW 556 (comp UK4), same pocket",
)

GLP1_NATIVE = Target(
    pdb="6X18",
    name="GLP-1R / GLP-1(7-36) / Gs (cryo-EM)",
    site="A",
    receptor_chain="R",
    ref_ligand="chain:P",
    resolution=2.1,
    note="endogenous agonist; separates semaglutide-specific from GLP-1 contacts",
)

# --- selectivity panel (class B1 relatives) ---------------------------------
GCGR = Target(
    pdb="6LMK", name="glucagon receptor / glucagon / Gs", site="-",
    receptor_chain="R", ref_ligand="chain:E", resolution=3.7,
    note="off-target: glucagon receptor",
)
GIPR = Target(
    pdb="7DTY", name="GIP receptor / GIP / Gs", site="-",
    receptor_chain="R", ref_ligand="chain:P", resolution=2.98,
    note="off-target: GIP receptor",
)
GLP2R = Target(
    pdb="7D68", name="GLP-2 receptor / GLP-2 / Gs", site="-",
    receptor_chain="R", ref_ligand="chain:P", resolution=3.0,
    note="off-target: GLP-2R. Semaglutide is GLP-1R selective; GLP-2R is the "
         "teduglutide target and is screened only for cross-reactivity.",
)

PRIMARY = [SEMAGLUTIDE_FULL, SEMAGLUTIDE_ECD, ORFORGLIPRON, DANUGLIPRON, GLP1_NATIVE]
PANEL = [GCGR, GIPR, GLP2R]
ALL = PRIMARY + PANEL

BY_PDB = {t.pdb: t for t in ALL}


def site_targets(site: str):
    return [t for t in PRIMARY if t.site == site]
