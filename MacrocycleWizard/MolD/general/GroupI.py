"""MacrocycleWizard/MolD/general/GroupI.py """
"""
Group I: Heteroatom related MolD for Overall Macrocycle Molecules
"""
from tqdm import tqdm
from rdkit import Chem
from ..base import MacrocycleCalculator
from rdkit.Chem.Lipinski import HeavyAtomCount
from rdkit.Chem import Descriptors
from ..base import _get_macrocycle_ring_mol_2


class GroupI(MacrocycleCalculator):
    """
    In the overall molecule layer only count N,O,S,P.
    As F and Cl is not likely to be in macrocycle ring.So we only count them in Group E.
    """
    def get_H10_Heteroatoms_Normalised(self):
        H10_Heteroatoms_Normalised = []
        for mol,ha in tqdm(zip(self.mols, self.HA)):
            hetero_atmo = Chem.rdMolDescriptors.CalcNumHeteroatoms(mol)
            hetero_atmo_normalised = hetero_atmo/ha
            H10_Heteroatoms_Normalised.append(hetero_atmo_normalised)
        return H10_Heteroatoms_Normalised
    
    def get_I01_Ratio_Total_N_to_O(self):
        """
        Calculate the ratio of all N atmos over O (TotalN+1)/(TotalO+1)
        Plus 1 to avoid divide 0
        """
        I01_Ratio_Total_N_to_Os = []
        for mol in tqdm(self.mols):
            num_nitrogens = 0
            num_oxygens = 0
            for atom in mol.GetAtoms():
                atomic_num = atom.GetAtomicNum()
                if atomic_num == 7:
                    num_nitrogens += 1
                elif atomic_num == 8:
                    num_oxygens += 1
            ratio_total_n_to_o = (num_nitrogens + 1) / (num_oxygens + 1)
            I01_Ratio_Total_N_to_Os.append(ratio_total_n_to_o)
        return I01_Ratio_Total_N_to_Os
    
    def get_I02_Total_Oxygens_Normalised(self):
        """
        Calculate normalised total oxygen count
        """
        I02_Total_Oxygens_Normalised = []
        for mol, ha in tqdm(zip(self.mols, self.HA)):
            atoms = mol.GetAtoms()
            Oxygen = sum(1 for atom in atoms if atom.GetAtomicNum() == 8)
            oxygen_normalised = Oxygen / ha
            I02_Total_Oxygens_Normalised.append(oxygen_normalised)
        return I02_Total_Oxygens_Normalised
    
    def get_I03_Total_Nitrogens_Normalised(self):
        """
        Calculate normalised total nitrogen count
        """
        I03_Total_Nitrogens_Normalised = []
        for mol, ha in tqdm(zip(self.mols, self.HA)):
            atoms = mol.GetAtoms()
            Nitrogen = sum(1 for atom in atoms if atom.GetAtomicNum() == 7)
            nitrogen_normalised = Nitrogen / ha
            I03_Total_Nitrogens_Normalised.append(nitrogen_normalised)
        return I03_Total_Nitrogens_Normalised
    
    def get_I04_Total_Sulfurs_Normalised(self):
        """
        Calculate normalised total sulfur count
        """
        I04_Total_Sulfurs_Normalised = []
        for mol, ha in tqdm(zip(self.mols, self.HA)):
            atoms = mol.GetAtoms()
            Sulfur = sum(1 for atom in atoms if atom.GetAtomicNum() == 16)
            sulfur_normalised = Sulfur / ha
            I04_Total_Sulfurs_Normalised.append(sulfur_normalised)
        return I04_Total_Sulfurs_Normalised
    
    def get_I05_Total_Phosphorus_Normalised(self):
        """
        Calculate normalised total phosphorus count
        """
        I05_Total_Phosphorus_Normalised = []
        for mol, ha in tqdm(zip(self.mols, self.HA)):
            atoms = mol.GetAtoms()
            Phosphorus = sum(1 for atom in atoms if atom.GetAtomicNum() == 15)
            phosphorus_normalised = Phosphorus / ha
            I05_Total_Phosphorus_Normalised.append(phosphorus_normalised)
        return I05_Total_Phosphorus_Normalised
    
    def get_I06_Num_Other_Heteroatom_Normalised(self):
        """
        Calculate normalised count of other heteroatoms
        (excluding H, C, N, O, S, P, Cl, F)
        """
        I06_Num_Other_Heteroatom_Normalised = []
        # Define atomic numbers to exclude: H(1), C(6), N(7), O(8), F(9), P(15), S(16), Cl(17)
        excluded_atoms = {1, 6, 7, 8, 9, 15, 16, 17}
        
        for mol, ha in tqdm(zip(self.mols, self.HA)):
            atoms = mol.GetAtoms()
            # Count atoms that are NOT in the excluded set
            other_heteroatoms = sum(1 for atom in atoms 
                                   if atom.GetAtomicNum() not in excluded_atoms)
            other_heteroatom_normalised = other_heteroatoms / ha
            I06_Num_Other_Heteroatom_Normalised.append(other_heteroatom_normalised)
        
        return I06_Num_Other_Heteroatom_Normalised