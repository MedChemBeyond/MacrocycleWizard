"""
Onion Module: Layered Scaffold Analysis

This module provides methods to extract various scaffold representations
from macrocyclic molecules, including ring SMILES, peripheral structures,
and Murcko scaffolds.
"""

from tqdm import tqdm
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.Chem import rdmolops
from ..base import MacrocycleCalculator

def _get_macrocycle_ring_mol_2(mol, strip=True):
    """
    Helper to identify the macrocycle ring and its atoms.
    Stereochemistry is removed to ensure consistent analysis.
    """
    mol = Chem.Mol(mol)
    Chem.RemoveStereochemistry(mol)
    Chem.Kekulize(mol, clearAromaticFlags=True)
    ri = mol.GetRingInfo()
    if not ri.AtomRings():
        return None, set()
        
    atoms_ring = max(ri.AtomRings(), key=len)
    
    if strip:
        macrocycle_smiles = AllChem.MolFragmentToSmiles(
            mol, atomsToUse=list(atoms_ring), isomericSmiles=False
        )
    else:
        query = Chem.MolFromSmarts('[!#1;!#7]~[R]*')
        matches = mol.GetSubstructMatches(query)
        atoms_to_use = list(atoms_ring) + [m[0] for m in matches]
        macrocycle_smiles = AllChem.MolFragmentToSmiles(
            mol, atomsToUse=atoms_to_use, isomericSmiles=False
        )
    
    macrocycle_mol = Chem.MolFromSmiles(macrocycle_smiles)
    if macrocycle_mol:
        mol_frags = rdmolops.GetMolFrags(macrocycle_mol, asMols=True)
        largest_mol = max(mol_frags, default=macrocycle_mol, key=lambda m: m.GetNumAtoms())
        return largest_mol, set(atoms_ring)
    return None, set(atoms_ring)

class OnionAnalyzer(MacrocycleCalculator):
    """
    OnionAnalyzer: Extract and analyse molecule scaffolds layer by layer.
    """
    
    def get_macrocycle_ring_smiles(self):
        """Macrocycle Ring SMILES (Stripped) without stereochemistry."""
        ring_smiles = []
        for mol in tqdm(self.ring_mol_stripped):
            ring_smiles.append(Chem.MolToSmiles(mol, isomericSmiles=False))
        return ring_smiles
    
    def get_macrocycle_peripheral_smiles(self):
        """Macrocycle Peripheral SMILES (Skeleton only) without stereochemistry."""
        def fallback_ring_smiles(mol_index):
            if hasattr(self, 'ring_mol_stripped') and mol_index < len(self.ring_mol_stripped):
                return Chem.MolToSmiles(
                    self.ring_mol_stripped[mol_index], isomericSmiles=False
                )
            return ""
    
        peripheral_smiles_list = []
        for i, mol in enumerate(tqdm(self.mols)):
            temp_mol = Chem.Mol(mol)
            Chem.RemoveStereochemistry(temp_mol)
            
            ri = temp_mol.GetRingInfo()
            if not ri.AtomRings():
                peripheral_smiles_list.append(fallback_ring_smiles(i))
                continue
                
            atoms_ring = set(max(ri.AtomRings(), key=len))
            peripheral_atoms = set()
    
            for ring_atom_idx in atoms_ring:
                ring_atom = temp_mol.GetAtomWithIdx(ring_atom_idx)
                for neighbor in ring_atom.GetNeighbors():
                    ni = neighbor.GetIdx()
                    if ni in atoms_ring or neighbor.GetAtomicNum() == 1 or neighbor.IsInRing():
                        continue
                    
                    is_single_heavy_atom = all(
                        nb2.GetAtomicNum() == 1 or nb2.GetIdx() == ring_atom_idx
                        for nb2 in neighbor.GetNeighbors()
                    )
                    if is_single_heavy_atom:
                        peripheral_atoms.add(ni)
    
            atoms_to_use = set(peripheral_atoms) | atoms_ring
            try:
                peripheral_smiles = Chem.MolFragmentToSmiles(
                    temp_mol,
                    atomsToUse=list(atoms_to_use),
                    isomericSmiles=False,
                    kekuleSmiles=True,
                    canonical=True,
                )
                peripheral_smiles_list.append(peripheral_smiles)
            except Exception:
                peripheral_smiles_list.append(fallback_ring_smiles(i))
    
        return peripheral_smiles_list

    # ======================================================================
    #                          Attached Groups
    # ======================================================================

    def get_attached_groups(self):
        """
        Attached Groups: One SMILES per molecule.
        Output contains the macrocycle ring and ALL correctly identified AGs.
        """
        out = []
        for mol in tqdm(self.mols):
            # Step 1: Remove stereochemistry to ensure a flat structure
            temp_mol = Chem.Mol(mol)
            Chem.RemoveStereochemistry(temp_mol)
            
            # Step 2: Extract macrocycle atoms
            try:
                _, mac_atoms = _get_macrocycle_ring_mol_2(temp_mol)
            except Exception:
                out.append("")
                continue
            
            if not mac_atoms:
                out.append("")
                continue
                
            mac_set = set(mac_atoms)
            
            # Step 3: Find all alpha atoms (heavy atoms bonded to macrocycle, not in it)
            alpha_atoms = set()
            for m_idx in mac_atoms:
                for nb in temp_mol.GetAtomWithIdx(m_idx).GetNeighbors():
                    ni = nb.GetIdx()
                    if ni in mac_set or nb.GetAtomicNum() == 1:
                        continue
                    alpha_atoms.add(ni)

            # Step 4: Aggregate all valid AG atoms
            total_atoms_to_use = set(mac_set)
            for alpha_idx in sorted(alpha_atoms):
                ag = self._compute_ag_atoms(temp_mol, alpha_idx, mac_set)
                if ag:
                    total_atoms_to_use |= set(ag)
            
            # Step 5: Convert the combined fragment to SMILES
            try:
                combined_smiles = Chem.MolFragmentToSmiles(
                    temp_mol,
                    atomsToUse=list(total_atoms_to_use),
                    canonical=True,
                    isomericSmiles=False
                )
                out.append(combined_smiles)
            except Exception:
                out.append("")
                
        return out

    @staticmethod
    def _compute_ag_atoms(mol, alpha_idx, mac_set):
        """
        Calculates atoms for an Attached Group starting from alpha_idx.
        Implements Rules 1-4.
        """
        alpha = mol.GetAtomWithIdx(alpha_idx)
        
        # Rule 3: alpha is part of a ring system
        if alpha.IsInRing():
            return OnionAnalyzer._ring_system_atoms(mol, alpha_idx, mac_set)

        # Rule 1 / 2 / 4: Build alpha's Unit
        unit = OnionAnalyzer._build_unit(mol, alpha_idx, mac_set)
        
        # Find external heavy-atom neighbours of the Unit (excluding macrocycle)
        external = set()
        for u in unit:
            for nb in mol.GetAtomWithIdx(u).GetNeighbors():
                ni = nb.GetIdx()
                if ni in unit or ni in mac_set or nb.GetAtomicNum() == 1:
                    continue
                external.add(ni)

        # Rule 1(iii) - Check for non-ring heteroatoms
        # If any external atom is a non-ring heteroatom, AG is only the Unit.
        ring_ext = {i for i in external if mol.GetAtomWithIdx(i).IsInRing()}
        non_ring_ext = external - ring_ext
        
        # Checking Rule 1(iii): any non-ring heteroatom in external?
        has_non_ring_heteroatom = any(
            mol.GetAtomWithIdx(i).GetAtomicNum() not in (1, 6) 
            for i in non_ring_ext
        )
        
        if has_non_ring_heteroatom:
            return set(unit)

        # Rule 1(ii): only connected to rings
        if ring_ext and not non_ring_ext:
            ag = set(unit)
            for ri in ring_ext:
                ag |= OnionAnalyzer._ring_system_atoms(mol, ri, mac_set)
            return ag
        
        # Rule 1(i): connected to non-ring carbon, or nothing (terminal)
        return set(unit)

    @staticmethod
    def _build_unit(mol, start_idx, mac_set):
        """Build Unit for a non-ring starting atom via Rule A and Rule B."""
        unit = {start_idx}
        frontier = {start_idx}
        while frontier:
            new_f = set()
            for idx in frontier:
                a = mol.GetAtomWithIdx(idx)
                for bond in a.GetBonds():
                    if bond.IsInRing(): continue
                    oi = bond.GetOtherAtomIdx(idx)
                    if oi in unit or oi in mac_set: continue
                    o = mol.GetAtomWithIdx(oi)
                    if o.GetAtomicNum() == 1: continue
                    bt = bond.GetBondType()
                    
                    # Rule A: double/triple bonds
                    if bt in (Chem.BondType.DOUBLE, Chem.BondType.TRIPLE):
                        unit.add(oi)
                        new_f.add(oi)
                        continue
                    # Rule B: heteroatom <-> sp3 carbon single bond
                    if bt == Chem.BondType.SINGLE:
                        a_het = a.GetAtomicNum() not in (1, 6)
                        o_het = o.GetAtomicNum() not in (1, 6)
                        a_sp3c = (a.GetAtomicNum() == 6 and
                                  a.GetHybridization() == Chem.HybridizationType.SP3 and
                                  not a.IsInRing())
                        o_sp3c = (o.GetAtomicNum() == 6 and
                                  o.GetHybridization() == Chem.HybridizationType.SP3 and
                                  not o.IsInRing())
                        if (a_het and o_sp3c) or (a_sp3c and o_het):
                            unit.add(oi)
                            new_f.add(oi)
            frontier = new_f
        return unit

    @staticmethod
    def _ring_system_atoms(mol, start_idx, mac_set):
        """Extract connected ring system atoms."""
        ri = mol.GetRingInfo()
        rings = [set(r) for r in ri.AtomRings()]
        pool = [r for r in rings if r != mac_set]
        seeds = [r for r in pool if start_idx in r]
        if not seeds: return {start_idx}
        atoms, visited = set(), set()
        queue = list(seeds)
        while queue:
            r = queue.pop(0)
            key = tuple(sorted(r))
            if key in visited: continue
            visited.add(key)
            atoms |= r
            for other in pool:
                ok = tuple(sorted(other))
                if ok in visited: continue
                if (r & other) - mac_set:
                    queue.append(other)
        atoms -= mac_set
        return atoms
    






    def get_macrocycle_ring_smiles_nonstripped(self):
        """
        Macrocycle Ring SMILES (Non-stripped)
        
        Extract the non-stripped macrocycle ring SMILES for each molecule.
        """
        ring_smiles_nonstripped = []
        for mol in tqdm(self.ring_mol):
            macrocycle_ring_smiles_nonstripped = Chem.MolToSmiles(mol)
            ring_smiles_nonstripped.append(macrocycle_ring_smiles_nonstripped)
        return ring_smiles_nonstripped
    
    def get_murcko_scaffold_smiles(self):
        """
        Murcko Scaffold SMILES
        
        Get Murcko scaffold SMILES for each molecule.
        The Murcko scaffold is the core structure obtained by removing
        side chains while retaining all ring systems and linkers.
        """
        murcko_scaffold_smiles = []
        for mol in tqdm(self.mols):
            # Skip invalid molecules
            if mol is None:
                murcko_scaffold_smiles.append(None)
                continue
            # Get scaffold directly from RDKit
            scaffold = MurckoScaffold.GetScaffoldForMol(mol)
            scaffold_smiles = Chem.MolToSmiles(scaffold)
            murcko_scaffold_smiles.append(scaffold_smiles)
        return murcko_scaffold_smiles

    def get_generic_murcko_scaffold_smiles(self):
        """
        Generic Murcko Scaffold SMILES
        
        Get generic Murcko scaffold SMILES for each molecule.
        The generic scaffold replaces all atoms with carbon and all
        bonds with single bonds, representing only the topological skeleton.
        """
        generic_murcko_scaffold_smiles = []
        for mol in tqdm(self.mols):
            # Skip invalid molecules
            if mol is None:
                generic_murcko_scaffold_smiles.append(None)
                continue
            # Get scaffold and make it generic
            scaffold = MurckoScaffold.GetScaffoldForMol(mol)
            generic_scaffold = MurckoScaffold.MakeScaffoldGeneric(scaffold)
            generic_scaffold_smiles = Chem.MolToSmiles(generic_scaffold)
            generic_murcko_scaffold_smiles.append(generic_scaffold_smiles)
        return generic_murcko_scaffold_smiles
    
    def get_all_onion_layers(self):
        """
        Get all onion layer representations in a single DataFrame
        
        Returns:
            pandas.DataFrame: DataFrame containing all onion layer representations
                from the core ring to peripheral structures and Murcko scaffolds
        """
        import pandas as pd
        
        # Get all onion layers
        ring_smiles = self.get_macrocycle_ring_smiles()
        peripheral_smiles = self.get_macrocycle_peripheral_smiles()
        attached_smiles = self.get_attached_groups()
        #ring_smiles_nonstripped = self.get_macrocycle_ring_smiles_nonstripped()
        #murcko_scaffolds = self.get_murcko_scaffold_smiles()
        #generic_scaffolds = self.get_generic_murcko_scaffold_smiles()
        
        # Create DataFrame with original SMILES and all onion layers
        onion_df = pd.DataFrame({
            'SMILES': self.smiles,
            'Macrocycle_Ring_SMILES': ring_smiles,
            'Macrocycle_Peripheral_SMILES': peripheral_smiles,
            'Attached_Groups_SMILES': attached_smiles,
            #'Macrocycle_Ring_SMILES_Nonstripped': ring_smiles_nonstripped,
            #'Murcko_Scaffold_SMILES': murcko_scaffolds,
            #'Generic_Murcko_Scaffold_SMILES': generic_scaffolds,
        
        })
        
        return onion_df