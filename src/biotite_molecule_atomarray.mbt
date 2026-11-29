///|
fn biotite_sdf_bond_type_to_bond_type(value : Int32) -> BondType {
  match value {
    2 => BondType::Double
    3 => BondType::Triple
    4 => BondType::Aromatic
    _ => BondType::Single
  }
}

///|
fn biotite_bond_type_to_sdf(value : BondType) -> Int32 {
  match value {
    BondType::Double => 2
    BondType::Triple => 3
    BondType::Aromatic => 4
    _ => 1
  }
}

///|
pub fn AtomArray::from_sdf_molecule(mol : SdfMolecule) -> AtomArray {
  let atoms : Array[Atom] = Array(capacity=mol.atoms.length())
  for atom in mol.atoms {
    atoms.push(
      Atom::new(
        name=atom.symbol,
        coord=Vector3::new(atom.x, atom.y, atom.z),
        resname=atom.symbol,
        chainid='A',
        resseq=atoms.length() + 1,
        element=atom.symbol,
        charge=atom.charge,
      ),
    )
  }
  let array = AtomArray::from_atoms(atoms)
  let mut bonds = BondList::new(n_atoms=array.len())
  for bond in mol.bonds {
    bonds = bonds.add(
      bond.atom1,
      bond.atom2,
      bond_type=biotite_sdf_bond_type_to_bond_type(bond.bond_type),
    )
  }
  array.set_bonds(bonds)
  array
}

///|
pub fn AtomArray::to_sdf_molecule(
  self : AtomArray,
  name : String,
) -> SdfMolecule {
  let atoms : Array[SdfAtom] = Array(capacity=self.len())
  let charges = self.get_annotation_int("charge")
  for i = 0; i < self.len(); i = i + 1 {
    let coord = self.coords[i]
    let charge = match charges {
      Some(values) => if i < values.length() { values[i] } else { 0 }
      None => 0
    }
    atoms.push(
      SdfAtom::new(self.elements[i], coord.x, coord.y, coord.z, charge),
    )
  }
  let bonds : Array[SdfBond] = Array(capacity=self.bonds.len())
  for bond in self.bonds.get_bonds() {
    bonds.push(
      SdfBond::new(
        bond.atom1,
        bond.atom2,
        biotite_bond_type_to_sdf(bond.bond_type),
      ),
    )
  }
  SdfMolecule::new(name, atoms, bonds)
}
