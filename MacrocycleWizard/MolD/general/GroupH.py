"""MacrocycleWizard/MolD/general/GroupH.py"""

"""
Group H: Other general MolD for Overall Macrocycle Molecules
"""

from tqdm import tqdm
from rdkit import Chem
from rdkit.Chem import rdmolops, Descriptors, rdMolDescriptors
from PyBioMed.PyMolecule import molproperty

from ..base import MacrocycleCalculator

class GroupH(MacrocycleCalculator):
    def get_H01_heavy_atom_count(self):
        return self.HA
    
    def get_H02_Num_Carbon_Atoms(self):
        H02_Num_Carbon_Atoms = []
        for mol in tqdm(self.mols):
            Num_Carbon_Atom = sum(1 for atom in mol.GetAtoms() if atom.GetSymbol() == 'C')
            H02_Num_Carbon_Atoms.append(Num_Carbon_Atom)
        return H02_Num_Carbon_Atoms

    def get_H03_num_of_rings(self):
        H03_num_rings = []
        for mol in tqdm(self.mols):
            num_ring = mol.GetRingInfo().NumRings()
            H03_num_rings.append(num_ring)
        return H03_num_rings
    
    def get_H04_num_of_aromatic_rings(self):
        """
        Count aromatic rings in each molecule
        Returns:
        list: List of aromatic ring counts for each molecule
        """
        H04_results = []
        for mol in tqdm(self.mols):
            # Find rings where all atoms are aromatic
            aromatic_rings = [ring for ring in mol.GetRingInfo().AtomRings()
                             if all(mol.GetAtomWithIdx(idx).GetIsAromatic() for idx in ring)]
            # Count the rings for this specific molecule
            H04_results.append(len(aromatic_rings))
        return H04_results
    
    #def get_H05_Num_of_Hetero_Rings():
    #    H05_hetero_rings = []
    #    return H05_hetero_rings

    def get_H06_Num_Charged_Atoms(self):
        H06_Num_Charged_Atoms = []
        for mol in tqdm(self.mols):
            Num_Charged_Atom = sum(1 for atom in mol.GetAtoms() if atom.GetFormalCharge() != 0)
            H06_Num_Charged_Atoms.append(Num_Charged_Atom)
        return H06_Num_Charged_Atoms
    
    def get_H07_Net_Charge(self):
        H07_Net_Charge = []
        for mol in tqdm(self.mols):
            net_charge = rdmolops.GetFormalCharge(mol)
            H07_Net_Charge.append(net_charge)
        return H07_Net_Charge
    
    def get_H08_fraction_sp3_carbons(self):
        """
        Calculate the fraction of sp3 hybridized carbon atoms for each molecule
        Returns:
        list: List of sp3 carbon fractions
        """
        H08_fraction_sp3_carbons = []
        for mol in tqdm(self.mols):
            sp3_carbons = 0
            total_carbons = 0
            for atom in mol.GetAtoms():
                if atom.GetSymbol() == 'C':  # Check if carbon atom
                    total_carbons += 1
                    if atom.GetHybridization() == Chem.HybridizationType.SP3:
                        sp3_carbons += 1
            # Calculate fraction for this specific molecule
            if total_carbons == 0:
                fraction_sp3_carbon = 0
            else:
                fraction_sp3_carbon = sp3_carbons / total_carbons
            H08_fraction_sp3_carbons.append(fraction_sp3_carbon)
        return H08_fraction_sp3_carbons
    
    def get_H09_Chiral_Centers_Normalised(self):
        H09_Chiral_Centers_Normalised = []
        for i, mol in enumerate(tqdm(self.mols)):
            chiral_centers = Chem.FindMolChiralCenters(mol)
            num_chiral_centers = len(chiral_centers)
            chiral_centers_normalized = num_chiral_centers / self.HA[i]
            H09_Chiral_Centers_Normalised.append(chiral_centers_normalized)
        return H09_Chiral_Centers_Normalised
    
    def get_H10_Heteroatoms_Normalised(self):
        H10_Heteroatoms_Normalised = []
        for mol,ha in tqdm(zip(self.mols, self.HA)):
            hetero_atmo = Chem.rdMolDescriptors.CalcNumHeteroatoms(mol)
            hetero_atmo_normalised = hetero_atmo/ha
            H10_Heteroatoms_Normalised.append(hetero_atmo_normalised)
        return H10_Heteroatoms_Normalised
    
    def get_H11_Degree_of_Unsaturation(self):
        """
        Here we calculate DOU is further calculated using the (empirical) equation:
        moleculeUnsaturation = (numCarbons) – [(numHydrogens)/2] – [(numHalogens)/2]
        + [(numNitrogens)/2] + [(numPhosphorus)/2] + 1
        We considered P the same as N. Chalcogen (氧组元素) does not contribute to DOU cal.
        """
        H11_Degree_of_Unsaturation = []
        for mol in tqdm(self.mols):
            num_carbons = sum(1 for atom in mol.GetAtoms() if atom.GetSymbol() == 'C')
            # H atoms not shown directly in the SMILES         
            num_hydrogens = 0
            for atom in mol.GetAtoms():
                num_hydrogens += atom.GetTotalNumHs()  
            # Count Pnictogen (氮族元素) atoms
            num_Pnictogen = sum(1 for atom in mol.GetAtoms() if atom.GetSymbol() in ['N','P'])
            num_halogens = sum(1 for atom in mol.GetAtoms() if atom.GetSymbol() in ['F', 'Cl', 'Br', 'I'])
            molecule_unsaturation = (num_carbons) - (num_hydrogens/2) - (num_halogens/2) + (num_Pnictogen/2) + 1
            H11_Degree_of_Unsaturation.append(molecule_unsaturation)
            #print(num_hydrogens)
        return H11_Degree_of_Unsaturation
    
    def get_H12_Hydrophilic_index(self):
        H12_Hydrophilic_index = []
        for mol in tqdm(self.mols):
            hy = molproperty.CalculateHydrophilicityFactor(mol)
            H12_Hydrophilic_index.append(hy)
        return H12_Hydrophilic_index