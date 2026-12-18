"""Check the chemical identity and coordinates of the added examples."""

from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from make_examples import CUSTOM, ISOPROPYL_ZDDP_SMILES, OUT

for stem, _, smiles, formula in CUSTOM:
    mol = Chem.MolFromMolFile(str(OUT / f"{stem}.mol"), removeHs=False)
    assert mol is not None and mol.GetConformer().Is3D()
    assert rdMolDescriptors.CalcMolFormula(mol) == formula
    assert Chem.MolToSmiles(Chem.RemoveHs(mol)) == Chem.MolToSmiles(Chem.MolFromSmiles(smiles))

mol = Chem.RWMol(Chem.MolFromMolFile(str(OUT / "zddp-diisopropyl.mol"), removeHs=False, sanitize=False))
zinc = next(atom for atom in mol.GetAtoms() if atom.GetSymbol() == "Zn")
neighbors = list(zinc.GetNeighbors())
assert len(neighbors) == 4 and all(atom.GetSymbol() == "S" for atom in neighbors)
conf = mol.GetConformer()
assert conf.Is3D()
for atom in neighbors:
    distance = (conf.GetAtomPosition(zinc.GetIdx()) - conf.GetAtomPosition(atom.GetIdx())).Length()
    assert 1.9 < distance < 2.6
    mol.RemoveBond(atom.GetIdx(), zinc.GetIdx())
    mol.AddBond(atom.GetIdx(), zinc.GetIdx(), Chem.BondType.DATIVE)
mol = mol.GetMol()
Chem.SanitizeMol(mol)
assert rdMolDescriptors.CalcMolFormula(mol) == "C12H28O4P2S4Zn"
assert Chem.GetFormalCharge(mol) == 0
assert Chem.MolToSmiles(Chem.RemoveHs(mol)) == Chem.MolToSmiles(Chem.MolFromSmiles(ISOPROPYL_ZDDP_SMILES))
print("Custom example identity, stereochemistry, and coordinates passed")
