"""Compatibility tests with values from 2025.09.4 and 2026.09.3."""
import unittest

from rdkit import Chem
from rdkit.Chem import rdMolDescriptors, rdForceFieldHelpers
from rdkit.Chem.PropertyOptions import PropertyOptions


def bondOrders(mol):
  return [b.GetBondTypeAsDouble() for b in mol.GetBonds()]


class TestPropertyOptions(unittest.TestCase):

  def setUp(self):
    self.native = PropertyOptions()
    self.legacy = PropertyOptions(legacy=True)

  def testAcceptors(self):
    for smi, expected in [('Cn1cccc1', 1), ('n1ccccc1', 1), ('CCO', 1), ('[NH4+]', 0)]:
      with self.subTest(smi=smi):
        mol = Chem.MolFromSmiles(smi)
        self.assertEqual(self.legacy.NumHAcceptors(mol), expected)
        self.assertEqual(self.native.NumHAcceptors(mol), rdMolDescriptors.CalcNumHBA(mol))
    self.assertEqual(self.native.NumHAcceptors(Chem.MolFromSmiles('Cn1cccc1')), 0)

  def testRotors(self):
    ethane = Chem.MolFromSmiles('CC')
    self.assertEqual(self.legacy.NumRotatableBonds(ethane), 0)
    explicit = Chem.AddHs(ethane)
    self.assertEqual(self.native.NumRotatableBonds(explicit), 0)
    self.assertEqual(self.legacy.NumRotatableBonds(explicit), 1)
    self.assertEqual(self.legacy.NumRotatableBonds(Chem.MolFromSmiles('CC(=O)NC')), 0)
    self.assertEqual(rdMolDescriptors.CalcNumRotatableBonds(explicit), 0)

  def testKekulize(self):
    mol = Chem.MolFromSmiles('Cc1ccc2cccccc1-2')
    current, previous = Chem.Mol(mol), Chem.Mol(mol)
    self.native.Kekulize(current, clearAromaticFlags=True)
    self.legacy.Kekulize(previous, clearAromaticFlags=True)
    Chem.Kekulize(mol, clearAromaticFlags=True)
    self.assertEqual(bondOrders(current), bondOrders(mol))
    self.assertFalse(any(b.GetIsAromatic() for b in previous.GetBonds()))
    self.assertEqual(bondOrders(previous), [1, 2] * 5 + [1, 1])
    self.assertNotEqual(bondOrders(current), bondOrders(previous))

  def testMMFF(self):
    mol = Chem.AddHs(Chem.MolFromSmiles('Cc1ccc2cccccc1-2'))
    current, previous = Chem.Mol(mol), Chem.Mol(mol)
    self.assertIsNotNone(self.legacy.MMFFGetMoleculeProperties(previous, 'MMFF94s'))
    self.assertIsNotNone(self.native.MMFFGetMoleculeProperties(current, 'MMFF94s'))
    rdForceFieldHelpers.MMFFGetMoleculeProperties(mol, 'MMFF94s')
    self.assertEqual(bondOrders(current), bondOrders(mol))
    self.assertEqual(bondOrders(previous)[:12], [1, 2] * 5 + [1, 1])

  def testDescriptorEntryPoints(self):
    from rdkit.Chem import Descriptors, Lipinski
    mol = Chem.MolFromSmiles('Cn1cccc1')
    explicit = Chem.AddHs(Chem.MolFromSmiles('CC'))
    for legacy, count in [(False, 0), (True, 1), (False, 0)]:
      self.assertEqual(Lipinski.NumHAcceptors(mol, legacy=legacy), count)
      self.assertEqual(Lipinski.NumRotatableBonds(explicit, legacy=legacy), count)
      self.assertEqual(Descriptors.CalcMolDescriptors(mol, legacy=legacy)['NumHAcceptors'],
                       count)
      self.assertEqual(Descriptors.CalcMolDescriptors(explicit, legacy=legacy)['NumRotatableBonds'],
                       count)

  def testInvalidFlag(self):
    with self.assertRaises(TypeError):
      PropertyOptions(legacy='False')


if __name__ == '__main__':
  unittest.main()
