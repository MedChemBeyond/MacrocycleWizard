# Group B Descriptors Related to the Macrocycle

from tqdm import tqdm
from rdkit import Chem
from rdkit.Chem import Descriptors
from ..base import MacrocycleCalculator
from ..base import _get_macrocycle_ring_mol_2

class GroupB(MacrocycleCalculator):
    def _get_sub_amide_count_for_mol(self, mol):
        macrocycle_mol = self.ring_mol[self.mols.index(mol)]
        free_amide_count = self._get_free_amide_count_for_mol(mol)
        all_amide_smart = Chem.MolFromSmarts('[#6](=[#8])-[#7]-[#6]')
        all_amide_count = len(macrocycle_mol.GetSubstructMatches(all_amide_smart))
        sub_amide_count = (all_amide_count - free_amide_count) / 2
        return sub_amide_count
    
    def _get_free_amide_count_for_mol(self, mol):
        macrocycle_mol = self.ring_mol[self.mols.index(mol)]
        free_amide_smart = Chem.MolFromSmarts('[Nh][CX3]=[O]')
        return len(macrocycle_mol.GetSubstructMatches(free_amide_smart))
    
 
    def _trace_group_from_atom(self, mol, start_atom_idx, ring_atoms, max_depth=1):
        group_atoms = [start_atom_idx]
        
        start_atom = mol.GetAtomWithIdx(start_atom_idx)
        for neigh in start_atom.GetNeighbors():
            if neigh.GetIdx() in ring_atoms:
                group_atoms.append(neigh.GetIdx())
        
        return group_atoms

    def get_B01_Normalised_Ring_Size(self):
        B01_Normalised_Ring_Sizes = []
        for ring_size, ha in tqdm(zip(self.ring_size, self.HA)):
            Normalised_Ring_Size = ring_size/ha
            B01_Normalised_Ring_Sizes.append(Normalised_Ring_Size)
        return B01_Normalised_Ring_Sizes
    
    def get_B02_Macrocycle_Fsp3(self):
        B02_Macrocycle_Fsp3 = []
        for mol, ring_mol_stripped, ring_size in tqdm(zip(self.mols, self.ring_mol_stripped, self.ring_size)):
            if ring_size == 0 or ring_mol_stripped.GetNumAtoms() == 0:
                macrocycle_fsp3 = 0
                B02_Macrocycle_Fsp3.append(macrocycle_fsp3)
                continue
            ring_atoms = set()
            for atom in ring_mol_stripped.GetAtoms():
                if atom.GetSymbol() == 'C' and atom.GetHybridization() == Chem.HybridizationType.SP3:
                    ring_atoms.add(atom.GetIdx())
            mc_sp3_carbons = len(ring_atoms)
            macrocycle_fsp3 = mc_sp3_carbons / ring_size if ring_size > 0 else 0
            B02_Macrocycle_Fsp3.append(macrocycle_fsp3)
            
        return B02_Macrocycle_Fsp3
    
    def get_B03_Ring_Chiral_Centers_Normalised(self):
        B03_Ring_Chiral_Centers_Normalised = []
        for i, mol in enumerate(tqdm(self.mols)):
            # Keep the sterochem information 
            mol_copy = Chem.Mol(mol)  
            _, atoms_ring = _get_macrocycle_ring_mol_2(mol_copy)
            all_chiral_centers = Chem.FindMolChiralCenters(mol_copy)
            carbon_chiral_centers_in_ring = []
            for atom_idx, chirality in all_chiral_centers:
                atom = mol_copy.GetAtomWithIdx(atom_idx)
                if atom.GetSymbol() == 'C' and atom_idx in atoms_ring:
                    carbon_chiral_centers_in_ring.append((atom_idx, chirality))
            num_carbon_chiral_centers = len(carbon_chiral_centers_in_ring)
            ring_size = self.ring_size[i]
            if ring_size > 0:  
                chiral_centers_normalized = num_carbon_chiral_centers / ring_size
            else:
                chiral_centers_normalized = 0
    
            B03_Ring_Chiral_Centers_Normalised.append(chiral_centers_normalized)
    
        return B03_Ring_Chiral_Centers_Normalised
    
    def get_B04_rComplxC(self):
        """
        Calculate Ring Complexity with only consider Carbon (rComplxC).
        
        Formula:
        rComplxC = [2(rC) - rCH ] / [2rC]
        
        Where:
        - rC: Number of carbon atoms in the main macrocycle ring
        - rCH: Number of C-H bonds in the main macrocycle ring (explicit and implicit)
    
        """
        B04_rComplxC = []
        
        for mol in tqdm(self.mols):
            mol = Chem.AddHs(mol)
            #AllChem.EmbedMolecule(mol)
            rings = mol.GetRingInfo().AtomRings()
            largest_ring = max(rings, key=len)
            ring_atoms_idx = set(largest_ring)
    
            num_MC_carbons = 0
            for idx in ring_atoms_idx:
                atom = mol.GetAtomWithIdx(idx)
                atomic_num = atom.GetAtomicNum()
                if atomic_num == 6:  
                    num_MC_carbons += 1
    
            num_MC_carbon_H_bonds = 0
            for idx in ring_atoms_idx:
                atom = mol.GetAtomWithIdx(idx)
                if atom.GetAtomicNum() == 6:  
                    neighbors = [neigh for neigh in atom.GetNeighbors()]
                    num_h_neighbors = sum(1 for neigh in neighbors if neigh.GetAtomicNum() == 1)
                    num_MC_carbon_H_bonds += num_h_neighbors
    
            numerator = (2 * num_MC_carbons) - num_MC_carbon_H_bonds
    
            denominator = (2 * num_MC_carbons)
            if denominator != 0:
                ring_complexity = numerator / denominator
            
            else:
                ring_complexity = 0
            
            B04_rComplxC.append(ring_complexity)
    
        return B04_rComplxC
    
    def get_B05_rComplxHet(self):
        """
        Calculate Ring Complexity with heteroatoms (rComplxHet).
        
        Formula:
        rComplxHet = [2(rC) - rCH + rN - rNH + r(S=O)] / [2(rC + rS) + rN]
        
        Where:
        - rC: Number of carbon atoms in the main macrocycle ring
        - rN: Number of nitrogen atoms in the main macrocycle ring
        - rS: Number of sulfur atoms in the main macrocycle ring
        - rCH: Number of C-H bonds in the main macrocycle ring (explicit and implicit)
        - rNH: Number of N-H bonds in the main macrocycle ring
        - r(S=O): Number of S=O bonds in the main macrocycle ring
        """
        B05_rComplxHet = []
        
        for mol in tqdm(self.mols):
            mol = Chem.AddHs(mol)
            #AllChem.EmbedMolecule(mol)
            rings = mol.GetRingInfo().AtomRings()
            largest_ring = max(rings, key=len)
            ring_atoms_idx = set(largest_ring)
            num_MC_carbons = 0
            num_MC_nitrogens = 0
            num_MC_sulfurs = 0
            for idx in ring_atoms_idx:
                atom = mol.GetAtomWithIdx(idx)
                atomic_num = atom.GetAtomicNum()
                if atomic_num == 6:  
                    num_MC_carbons += 1
                elif atomic_num == 7:  
                    num_MC_nitrogens += 1
                elif atomic_num == 16:  
                    num_MC_sulfurs += 1
            num_MC_carbon_H_bonds = 0
            for idx in ring_atoms_idx:
                atom = mol.GetAtomWithIdx(idx)
                if atom.GetAtomicNum() == 6:  
                    neighbors = [neigh for neigh in atom.GetNeighbors()]
                    num_h_neighbors = sum(1 for neigh in neighbors if neigh.GetAtomicNum() == 1)
                    num_MC_carbon_H_bonds += num_h_neighbors
            num_MC_nitrogen_H_bonds = 0
            for idx in ring_atoms_idx:
                atom = mol.GetAtomWithIdx(idx)
                if atom.GetAtomicNum() == 7:  
                    neighbors = [neigh for neigh in atom.GetNeighbors()]
                    num_h_neighbors = sum(1 for neigh in neighbors if neigh.GetAtomicNum() == 1)
                    num_MC_nitrogen_H_bonds += num_h_neighbors
            num_MC_sulfur_O_bonds = 0
            if num_MC_sulfurs > 0:
                s_o_pattern = Chem.MolFromSmarts('[#16]=O')
                matches = mol.GetSubstructMatches(s_o_pattern)
                for match in matches:
                    sulfur_idx = match[0]  
                    if sulfur_idx in ring_atoms_idx:
                        #print(f"  Found S=O bond with ring sulfur at index {sulfur_idx}")
                        num_MC_sulfur_O_bonds += 1    
            numerator = (2 * num_MC_carbons) - num_MC_carbon_H_bonds + \
                        (num_MC_nitrogens) - num_MC_nitrogen_H_bonds + \
                        num_MC_sulfur_O_bonds
            denominator = (2 * num_MC_carbons) + num_MC_nitrogens + (2 * num_MC_sulfurs)
            if denominator != 0:
                ring_complexity = numerator / denominator
            else:
                 ring_complexity = 0
            
            B05_rComplxHet.append(ring_complexity)
        return B05_rComplxHet
    
    def get_B06_macrocycle_amide_ratio(self):
        B06_macrocycle_amide_ratios = []
        for MRS, mol in enumerate(tqdm(self.mols)):
            free_amide_count = self._get_free_amide_count_for_mol(mol)
            sub_amide_count = self._get_sub_amide_count_for_mol(mol)
            overall_amide_count = free_amide_count + sub_amide_count
            ring_size = self.ring_size[MRS]  
            amide_ratio = overall_amide_count * 3 / ring_size
            B06_macrocycle_amide_ratios.append(amide_ratio)
        return B06_macrocycle_amide_ratios
    
    #def get_B07_Num_Other_Macrocycle(self):
    #    B07_Num_Other_Macrocycle = []
    #    return B07_Num_Other_Macrocycle
    #
    #def get_B08_Num_Exocyclic_Atom(self):
    #    B08_Num_Exocyclic_Atom = []
    #    return B08_Num_Exocyclic_Atom
    
    
    
