from tqdm import tqdm
from rdkit import Chem
from ..base import MacrocycleCalculator
from rdkit.Chem.Lipinski import HeavyAtomCount
from rdkit.Chem import Descriptors
from ..base import _get_macrocycle_ring_mol_2


class GroupI(MacrocycleCalculator):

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
        
    def get_I02_PeriphHetero_over_PeriphHA(self):
        I02_PeriphHetero_over_PeriphHA = []
        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_peripheral_heavy_atoms = 0
            sum_peripheral_hetero_atoms = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    peripheral_atoms = HeavyAtomCount(fragment_mol)
                    if peripheral_atoms == 1: 
                        sum_peripheral_heavy_atoms += peripheral_atoms
                        hetero_atoms = Chem.rdMolDescriptors.CalcNumHeteroatoms(fragment_mol)
                        sum_peripheral_hetero_atoms += hetero_atoms
            if sum_peripheral_heavy_atoms > 0:  
                normalized_value = sum_peripheral_hetero_atoms / sum_peripheral_heavy_atoms
            else:
                normalized_value = 0
            I02_PeriphHetero_over_PeriphHA.append(normalized_value)
        return I02_PeriphHetero_over_PeriphHA


    
    def get_I03_Ratio_Periph_N_to_O(self):
        I03_Ratio_Periph_N_to_Os = []
        for fragments in tqdm(self.fragment_smiles):
            num_peripheral_nitrogens = 0
            num_peripheral_oxygens = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    if HeavyAtomCount(fragment_mol) == 1:
                        for atom in fragment_mol.GetAtoms():
                            atomic_num = atom.GetAtomicNum()
                            if atomic_num == 7:  
                                num_peripheral_nitrogens += 1
                            elif atomic_num == 8:  
                                num_peripheral_oxygens += 1
            ratio_periph_n_to_o = (num_peripheral_nitrogens + 1) / (num_peripheral_oxygens + 1)
            I03_Ratio_Periph_N_to_Os.append(ratio_periph_n_to_o)
        return I03_Ratio_Periph_N_to_Os
    

    def get_I04_PeriphO_over_PeriphHA(self):
        I04_PeriphO_over_PeriphHA = []
        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_peripheral_heavy_atoms = 0
            sum_peripheral_oxygen_atoms = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    peripheral_atoms = HeavyAtomCount(fragment_mol)
                    if peripheral_atoms == 1:  
                        sum_peripheral_heavy_atoms += peripheral_atoms
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 8: 
                                sum_peripheral_oxygen_atoms += 1
            if sum_peripheral_heavy_atoms > 0: 
                normalized_value = sum_peripheral_oxygen_atoms / sum_peripheral_heavy_atoms
            else:
                normalized_value = 0
            I04_PeriphO_over_PeriphHA.append(normalized_value)
        return I04_PeriphO_over_PeriphHA
    
    #def get_I05_Num_Other_Heteroatom(self):
    #    I05_Num_Other_Heteroatom = []
    #    return I05_Num_Other_Heteroatom