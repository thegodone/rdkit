"""Select three RDKit property definitions per calculation, without global switches.

  >>> from rdkit import Chem
  >>> from rdkit.Chem.PropertyOptions import PropertyOptions
  >>> mol = Chem.MolFromSmiles("Cn1cccc1")
  >>> [PropertyOptions(legacy=flag).NumHAcceptors(mol) for flag in (False, True)]
  [0, 1]

Use a fresh molecule for each MMFF calculation: MMFF changes aromaticity in place.
The legacy setting targets the RDKit 2025.09.4 definitions of these operations
only. It does not change other descriptors, sanitization, or global defaults.
"""
from dataclasses import dataclass

from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

# Release_2025_09_4, Code/GraphMol/Descriptors/Lipinski.cpp, before PRs
# 9060 and 9096. NonStrict is not the old strict rotatable-bond definition.
_HBA = Chem.MolFromSmarts(
  '[$([O,S;H1;v2]-[!$(*=[O,N,P,S])]),$([O,S;H0;v2]),$([O,S;-]),$('
  '[N;v3;!$(N-*=!@[O,N,P,S])]),$([nH0,o,s;+0])]')
_ROT = Chem.MolFromSmarts(
  '[!$(*#*)&!D1&!$(C(F)(F)F)&!$(C(Cl)(Cl)Cl)&!$(C(Br)(Br)Br)&!$(C([CH3])('
  '[CH3])[CH3])&!$([CD3](=[N,O,S])-!@[#7,O,S!D1])&!$([#7,O,S!D1]-!@[CD3]='
  '[N,O,S])&!$([CD3](=[N+])-!@[#7!D1])&!$([#7!D1]-!@[CD3]=[N+])]-,:;!@[!$'
  '(*#*)&!D1&!$(C(F)(F)F)&!$(C(Cl)(Cl)Cl)&!$(C(Br)(Br)Br)&!$(C([CH3])(['
  'CH3])[CH3])]')


@dataclass(frozen=True)
class PropertyOptions:
  """Native by default. Set legacy=True for all three older definitions."""

  legacy: bool = False

  def __post_init__(self):
    if not isinstance(self.legacy, bool):
      raise TypeError("legacy must be a bool")

  def NumHAcceptors(self, mol):
    """Count acceptors, including degree-three aromatic N in legacy mode."""
    if self.legacy:
      return len(mol.GetSubstructMatches(Chem.Mol(_HBA), uniquify=True))
    return rdMolDescriptors.CalcNumHBA(mol)

  def NumRotatableBonds(self, mol):
    """Use the pre-9096 strict pattern in legacy mode, including on explicit Hs."""
    if self.legacy:
      return len(mol.GetSubstructMatches(Chem.Mol(_ROT), uniquify=True))
    return rdMolDescriptors.CalcNumRotatableBonds(mol)

  def Kekulize(self, mol, clearAromaticFlags=False):
    """Kekulize in place, using input order in legacy mode."""
    Chem.Kekulize(mol, clearAromaticFlags=clearAromaticFlags, canonical=not self.legacy)

  def MMFFGetMoleculeProperties(self, mol, mmffVariant='MMFF94', mmffVerbosity=0):
    """Use the selected Kekule form before MMFF assigns its own aromaticity."""
    from rdkit.Chem import rdForceFieldHelpers
    if self.legacy and any(atom.GetIsAromatic() for atom in mol.GetAtoms()):
      self.Kekulize(mol, clearAromaticFlags=True)
    return rdForceFieldHelpers.MMFFGetMoleculeProperties(mol, mmffVariant, mmffVerbosity)
