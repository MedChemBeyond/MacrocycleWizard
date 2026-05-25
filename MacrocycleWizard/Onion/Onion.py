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
    

    def get_macrocycle_alpha_atoms_smiles(self):
        """
        All alpha heavy atoms directly connected to the macrocycle ring,
        along with the macrocycle ring itself.

        Alpha atoms are the first non-hydrogen atoms directly connected to the
        macrocycle ring, regardless of whether they belong to an aromatic ring 
        (like benzene) or a large chain.
        """
        def fallback_ring_smiles(mol_index):
            if hasattr(self, 'ring_mol_stripped') and mol_index < len(self.ring_mol_stripped):
                return Chem.MolToSmiles(
                    self.ring_mol_stripped[mol_index], isomericSmiles=False
                )
            return ""

        alpha_smiles_list = []
        for i, mol in enumerate(tqdm(self.mols)):
            temp_mol = Chem.Mol(mol)
            Chem.RemoveStereochemistry(temp_mol)
            
            # 关键修复：显式进行凯库勒化并清除芳香标记
            # 这样在切碎外接苯环时，孤立的 Alpha 碳原子不会引发 RDKit 的 KekulizeException
            try:
                Chem.Kekulize(temp_mol, clearAromaticFlags=True)
            except Exception:
                # 如果极个别特殊分子凯库勒化失败，保留原样尝试后续步骤
                pass

            ri = temp_mol.GetRingInfo()
            if not ri.AtomRings():
                alpha_smiles_list.append(fallback_ring_smiles(i))
                continue

            atoms_ring = set(max(ri.AtomRings(), key=len))
            alpha_atoms = set()

            for ring_atom_idx in atoms_ring:
                ring_atom = temp_mol.GetAtomWithIdx(ring_atom_idx)
                for neighbour in ring_atom.GetNeighbors():
                    ni = neighbour.GetIdx()
                    if ni in atoms_ring or neighbour.GetAtomicNum() == 1:
                        continue
                    alpha_atoms.add(ni)

            # 合并大环原子与捕获到的 Alpha 原子（包含外接苯环的第一个碳原子）
            atoms_to_use = atoms_ring | alpha_atoms

            try:
                alpha_smiles = Chem.MolFragmentToSmiles(
                    temp_mol,
                    atomsToUse=list(atoms_to_use),
                    isomericSmiles=False,
                    kekuleSmiles=True,
                    canonical=True,
                )
                alpha_smiles_list.append(alpha_smiles)
            except Exception:
                # 触发异常时安全回退至仅大环结构
                alpha_smiles_list.append(fallback_ring_smiles(i))

        return alpha_smiles_list
    
    def get_macrocycle_alpha_atoms_smarts(self):
        """
        Extract the macrocycle ring and its alpha heavy atoms as a highly 
        detailed SMARTS pattern, preserving rich chemical information 
        (aromaticity, degree, ring sizes, and hybridisation) for each atom.
        """
        smarts_list = []
        for mol in tqdm(self.mols):
            temp_mol = Chem.Mol(mol)
            # Retain original stereochemistry and aromaticity to accurately optimise properties
            
            ri = temp_mol.GetRingInfo()
            if not ri.AtomRings():
                smarts_list.append("")
                continue

            # Identify macrocycle ring atoms
            atoms_ring = set(max(ri.AtomRings(), key=len))
            alpha_atoms = set()

            # Identify alpha heavy atoms (including those from external aromatic rings)
            for ring_atom_idx in atoms_ring:
                ring_atom = temp_mol.GetAtomWithIdx(ring_atom_idx)
                for neighbour in ring_atom.GetNeighbors():
                    ni = neighbour.GetIdx()
                    if ni in atoms_ring or neighbour.GetAtomicNum() == 1:
                        continue
                    alpha_atoms.add(ni)

            atoms_to_use = atoms_ring | alpha_atoms
            if not atoms_to_use:
                smarts_list.append("")
                continue

            # Construct custom SMARTS tokens for each valid atom index
            custom_symbols = [""] * temp_mol.GetNumAtoms()
            for idx in atoms_to_use:
                atom = temp_mol.GetAtomWithIdx(idx)
                
                # 1) Aromaticity & Element Symbol
                symbol = atom.GetSymbol()
                symbol = symbol.lower() if atom.GetIsAromatic() else symbol.upper()
                
                # 2) Substituents (Degree) & Hydrogen count
                deg = atom.GetDegree()
                num_hs = atom.GetTotalNumHs()
                
                # 3) Ring sizes the atom belongs to (handles multiple rings gracefully)
                ring_sizes = []
                for ring in ri.AtomRings():
                    if idx in ring:
                        ring_sizes.append(len(ring))
                ring_str = "".join(f"&r{size}" for size in sorted(ring_sizes))
                
                # 4) Hybridisation state mapping
                hyb = atom.GetHybridization()
                hyb_str = ""
                if hyb == Chem.HybridizationType.SP:
                    hyb_str = "&^1"
                elif hyb == Chem.HybridizationType.SP2:
                    hyb_str = "&^2"
                elif hyb == Chem.HybridizationType.SP3:
                    hyb_str = "&^3"
                elif hyb == Chem.HybridizationType.SP3D:
                    hyb_str = "&^4"
                elif hyb == Chem.HybridizationType.SP3D2:
                    hyb_str = "&^5"

                # Assemble the comprehensive SMARTS expression for this node
                custom_symbols[idx] = f"[{symbol}&D{deg}&H{num_hs}{ring_str}{hyb_str}]"

            try:
                # Interconnect the custom atom tokens with explicit chemical bond operators
                fragment_smarts = Chem.MolFragmentToSmiles(
                    temp_mol,
                    atomsToUse=list(atoms_to_use),
                    atomSymbols=custom_symbols,
                    allBondsExplicit=True,
                    isomericSmiles=True,
                )
                smarts_list.append(fragment_smarts)
            except Exception:
                smarts_list.append("")

        return smarts_list
    def get_macrocycle_alpha_atoms_smarts_simple(self):
        """
        Extract the macrocycle ring plus directly attached alpha heavy atoms
        as a hybrid pattern:

        - macrocycle ring atoms are emitted as ordinary SMILES atom tokens;
        - alpha atoms are emitted as detailed SMARTS atom tokens;
        - only bonds between the ring and alpha atoms are made explicit, so
          C-alpha, O-alpha, and carbonyl alpha atoms are displayed as -[...] or =[...].

        This avoids the previous isotope + regex replacement workflow and
        prevents the ring atoms from being converted into long SMARTS tokens.
        """

        def fallback_ring_smiles(mol_index):
            if hasattr(self, 'ring_mol_stripped') and mol_index < len(self.ring_mol_stripped):
                return Chem.MolToSmiles(
                    self.ring_mol_stripped[mol_index], isomericSmiles=False
                )
            return ""

        def alpha_atom_smarts(atom, ring_info):
            """Detailed SMARTS token for one alpha atom in the original molecule."""
            symbol = atom.GetSymbol()
            if atom.GetIsAromatic():
                symbol = symbol.lower()

            deg = atom.GetDegree()
            num_hs = atom.GetTotalNumHs()

            ring_sizes = [len(ring) for ring in ring_info.AtomRings() if atom.GetIdx() in ring]
            ring_str = "".join(f"&r{size}" for size in sorted(ring_sizes))

            hyb = atom.GetHybridization()
            hyb_map = {
                Chem.HybridizationType.SP: "&^1",
                Chem.HybridizationType.SP2: "&^2",
                Chem.HybridizationType.SP3: "&^3",
                Chem.HybridizationType.SP3D: "&^4",
                Chem.HybridizationType.SP3D2: "&^5",
            }
            hyb_str = hyb_map.get(hyb, "")

            return f"[{symbol}&D{deg}&H{num_hs}{ring_str}{hyb_str}]"

        def ordinary_atom_smiles_token(mol_for_smiles, atom_idx):
            """Single-atom ordinary SMILES token used for ring atoms."""
            try:
                return Chem.MolFragmentToSmiles(
                    mol_for_smiles,
                    atomsToUse=[atom_idx],
                    isomericSmiles=False,
                    kekuleSmiles=True,
                    canonical=True,
                )
            except Exception:
                atom = mol_for_smiles.GetAtomWithIdx(atom_idx)
                symbol = atom.GetSymbol()
                return symbol.lower() if atom.GetIsAromatic() else symbol

        def explicit_alpha_bond_symbol(bond):
            """SMARTS/SMILES bond symbol for bonds touching an alpha atom."""
            bond_type = bond.GetBondType()
            if bond_type == Chem.BondType.SINGLE:
                return "-"
            if bond_type == Chem.BondType.DOUBLE:
                return "="
            if bond_type == Chem.BondType.TRIPLE:
                return "#"
            if bond_type == Chem.BondType.AROMATIC:
                return ":"
            return ""

        smarts_list = []

        for i, mol in enumerate(tqdm(self.mols)):
            if mol is None:
                smarts_list.append(fallback_ring_smiles(i))
                continue

            # query_mol preserves aromaticity/hybridisation for alpha SMARTS.
            query_mol = Chem.Mol(mol)
            Chem.RemoveStereochemistry(query_mol)

            ring_info = query_mol.GetRingInfo()
            if not ring_info.AtomRings():
                smarts_list.append(fallback_ring_smiles(i))
                continue

            atoms_ring = set(max(ring_info.AtomRings(), key=len))

            alpha_atoms = set()
            for ring_atom_idx in atoms_ring:
                ring_atom = query_mol.GetAtomWithIdx(ring_atom_idx)
                for neighbour in ring_atom.GetNeighbors():
                    ni = neighbour.GetIdx()
                    if ni in atoms_ring or neighbour.GetAtomicNum() == 1:
                        continue
                    alpha_atoms.add(ni)

            atoms_to_use = atoms_ring | alpha_atoms
            if not atoms_to_use:
                smarts_list.append(fallback_ring_smiles(i))
                continue

            # smiles_mol is used only for ordinary SMILES rendering of the ring.
            # Kekulisation avoids isolated-aromatic-atom problems when only the
            # first atom of an external aromatic substituent is retained.
            smiles_mol = Chem.Mol(query_mol)
            try:
                Chem.Kekulize(smiles_mol, clearAromaticFlags=True)
            except Exception:
                smiles_mol = Chem.Mol(query_mol)

            atom_symbols = [""] * smiles_mol.GetNumAtoms()
            for idx in atoms_to_use:
                if idx in alpha_atoms:
                    atom_symbols[idx] = alpha_atom_smarts(query_mol.GetAtomWithIdx(idx), ring_info)
                else:
                    atom_symbols[idx] = ordinary_atom_smiles_token(smiles_mol, idx)

            bond_symbols = [""] * smiles_mol.GetNumBonds()
            for bond in smiles_mol.GetBonds():
                begin = bond.GetBeginAtomIdx()
                end = bond.GetEndAtomIdx()
                if begin not in atoms_to_use or end not in atoms_to_use:
                    continue
                if (begin in alpha_atoms) ^ (end in alpha_atoms):
                    bond_symbols[bond.GetIdx()] = explicit_alpha_bond_symbol(bond)

            try:
                hybrid_smarts = Chem.MolFragmentToSmiles(
                    smiles_mol,
                    atomsToUse=list(atoms_to_use),
                    atomSymbols=atom_symbols,
                    bondSymbols=bond_symbols,
                    isomericSmiles=False,
                    kekuleSmiles=True,
                    canonical=True,
                    allBondsExplicit=False,
                )
                smarts_list.append(hybrid_smarts)
            except Exception:
                smarts_list.append(fallback_ring_smiles(i))

        return smarts_list

    def get_macrocycle_substituent_smiles(self):
        """Macrocycle Substituent SMILES without stereochemistry.

        Rule:
        - Keep the macrocycle ring.
        - Define peripheral atoms using the same rule as get_macrocycle_peripheral_smiles().
        - Any non-ring heavy-atom substituent attached to the macrocycle ring
          that is NOT peripheral is counted as substituent.
        """
        def fallback_ring_smiles(mol_index):
            if hasattr(self, 'ring_mol_stripped') and mol_index < len(self.ring_mol_stripped):
                return Chem.MolToSmiles(
                    self.ring_mol_stripped[mol_index],
                    isomericSmiles=False
                )
            return ""

        def is_peripheral_atom(atom, ring_atom_idx, atoms_ring):
            """Same definition as in get_macrocycle_peripheral_smiles()."""
            atom_idx = atom.GetIdx()

            if atom_idx in atoms_ring or atom.GetAtomicNum() == 1 or atom.IsInRing():
                return False

            return all(
                nb.GetAtomicNum() == 1 or nb.GetIdx() == ring_atom_idx
                for nb in atom.GetNeighbors()
            )

        substituent_smiles_list = []

        for i, mol in enumerate(tqdm(self.mols)):
            temp_mol = Chem.Mol(mol)
            Chem.RemoveStereochemistry(temp_mol)

            ri = temp_mol.GetRingInfo()
            if not ri.AtomRings():
                substituent_smiles_list.append(fallback_ring_smiles(i))
                continue

            atoms_ring = set(max(ri.AtomRings(), key=len))

            peripheral_atoms = set()
            substituent_start_atoms = set()

            # 1. 先找 macrocycle ring 上直接连接的 peripheral atoms
            # 2. 其他直接连接的 ring 外重原子，都作为 substituent 起点
            for ring_atom_idx in atoms_ring:
                ring_atom = temp_mol.GetAtomWithIdx(ring_atom_idx)

                for neighbor in ring_atom.GetNeighbors():
                    ni = neighbor.GetIdx()

                    if ni in atoms_ring or neighbor.GetAtomicNum() == 1:
                        continue

                    if is_peripheral_atom(neighbor, ring_atom_idx, atoms_ring):
                        peripheral_atoms.add(ni)
                    else:
                        substituent_start_atoms.add(ni)

            def collect_substituent_component(start_idx):
                """Collect all heavy atoms outside macrocycle ring, excluding peripheral atoms."""
                component = set()
                stack = [start_idx]

                while stack:
                    atom_idx = stack.pop()

                    if atom_idx in component:
                        continue

                    if atom_idx in atoms_ring:
                        continue

                    if atom_idx in peripheral_atoms:
                        continue

                    atom = temp_mol.GetAtomWithIdx(atom_idx)

                    if atom.GetAtomicNum() == 1:
                        continue

                    component.add(atom_idx)

                    for nb in atom.GetNeighbors():
                        nb_idx = nb.GetIdx()

                        if nb_idx in atoms_ring:
                            continue

                        if nb_idx in peripheral_atoms:
                            continue

                        if nb.GetAtomicNum() == 1:
                            continue

                        stack.append(nb_idx)

                return component

            substituent_atoms = set()

            for start_idx in substituent_start_atoms:
                substituent_atoms.update(
                    collect_substituent_component(start_idx)
                )

            atoms_to_use = atoms_ring | substituent_atoms

            try:
                substituent_smiles = Chem.MolFragmentToSmiles(
                    temp_mol,
                    atomsToUse=list(atoms_to_use),
                    isomericSmiles=False,
                    kekuleSmiles=True,
                    canonical=True,
                )
                substituent_smiles_list.append(substituent_smiles)
            except Exception:
                substituent_smiles_list.append(fallback_ring_smiles(i))

        return substituent_smiles_list

    # ======================================================================
    #                          Attached Groups
    # ======================================================================
#
#    def get_attached_groups(self):
#        """
#        Attached Groups: One SMILES per molecule.
#        Output contains the macrocycle ring and ALL correctly identified AGs.
#        """
#        out = []
#        for mol in tqdm(self.mols):
#            # Step 1: Remove stereochemistry to ensure a flat structure
#            temp_mol = Chem.Mol(mol)
#            Chem.RemoveStereochemistry(temp_mol)
#            
#            # Step 2: Extract macrocycle atoms
#            try:
#                _, mac_atoms = _get_macrocycle_ring_mol_2(temp_mol)
#            except Exception:
#                out.append("")
#                continue
#            
#            if not mac_atoms:
#                out.append("")
#                continue
#                
#            mac_set = set(mac_atoms)
#            
#            # Step 3: Find all alpha atoms (heavy atoms bonded to macrocycle, not in it)
#            alpha_atoms = set()
#            for m_idx in mac_atoms:
#                for nb in temp_mol.GetAtomWithIdx(m_idx).GetNeighbors():
#                    ni = nb.GetIdx()
#                    if ni in mac_set or nb.GetAtomicNum() == 1:
#                        continue
#                    alpha_atoms.add(ni)
#
#            # Step 4: Aggregate all valid AG atoms
#            total_atoms_to_use = set(mac_set)
#            for alpha_idx in sorted(alpha_atoms):
#                ag = self._compute_ag_atoms(temp_mol, alpha_idx, mac_set)
#                if ag:
#                    total_atoms_to_use |= set(ag)
#            
#            # Step 5: Convert the combined fragment to SMILES
#            try:
#                combined_smiles = Chem.MolFragmentToSmiles(
#                    temp_mol,
#                    atomsToUse=list(total_atoms_to_use),
#                    canonical=True,
#                    isomericSmiles=False
#                )
#                out.append(combined_smiles)
#            except Exception:
#                out.append("")
#                
#        return out
#
#    @staticmethod
#    def _compute_ag_atoms(mol, alpha_idx, mac_set):
#        """
#        Calculates atoms for an Attached Group starting from alpha_idx.
#        Implements Rules 1-4.
#        """
#        alpha = mol.GetAtomWithIdx(alpha_idx)
#        
#        # Rule 3: alpha is part of a ring system
#        if alpha.IsInRing():
#            return OnionAnalyzer._ring_system_atoms(mol, alpha_idx, mac_set)
#
#        # Rule 1 / 2 / 4: Build alpha's Unit
#        unit = OnionAnalyzer._build_unit(mol, alpha_idx, mac_set)
#        
#        # Find external heavy-atom neighbours of the Unit (excluding macrocycle)
#        external = set()
#        for u in unit:
#            for nb in mol.GetAtomWithIdx(u).GetNeighbors():
#                ni = nb.GetIdx()
#                if ni in unit or ni in mac_set or nb.GetAtomicNum() == 1:
#                    continue
#                external.add(ni)
#
#        # Rule 1(iii) - Check for non-ring heteroatoms
#        # If any external atom is a non-ring heteroatom, AG is only the Unit.
#        ring_ext = {i for i in external if mol.GetAtomWithIdx(i).IsInRing()}
#        non_ring_ext = external - ring_ext
#        
#        # Checking Rule 1(iii): any non-ring heteroatom in external?
#        has_non_ring_heteroatom = any(
#            mol.GetAtomWithIdx(i).GetAtomicNum() not in (1, 6) 
#            for i in non_ring_ext
#        )
#        
#        if has_non_ring_heteroatom:
#            return set(unit)
#
#        # Rule 1(ii): only connected to rings
#        if ring_ext and not non_ring_ext:
#            ag = set(unit)
#            for ri in ring_ext:
#                ag |= OnionAnalyzer._ring_system_atoms(mol, ri, mac_set)
#            return ag
#        
#        # Rule 1(i): connected to non-ring carbon, or nothing (terminal)
#        return set(unit)
#
#    @staticmethod
#    def _build_unit(mol, start_idx, mac_set):
#        """Build Unit for a non-ring starting atom via Rule A and Rule B."""
#        unit = {start_idx}
#        frontier = {start_idx}
#        while frontier:
#            new_f = set()
#            for idx in frontier:
#                a = mol.GetAtomWithIdx(idx)
#                for bond in a.GetBonds():
#                    if bond.IsInRing(): continue
#                    oi = bond.GetOtherAtomIdx(idx)
#                    if oi in unit or oi in mac_set: continue
#                    o = mol.GetAtomWithIdx(oi)
#                    if o.GetAtomicNum() == 1: continue
#                    bt = bond.GetBondType()
#                    
#                    # Rule A: double/triple bonds
#                    if bt in (Chem.BondType.DOUBLE, Chem.BondType.TRIPLE):
#                        unit.add(oi)
#                        new_f.add(oi)
#                        continue
#                    # Rule B: heteroatom <-> sp3 carbon single bond
#                    if bt == Chem.BondType.SINGLE:
#                        a_het = a.GetAtomicNum() not in (1, 6)
#                        o_het = o.GetAtomicNum() not in (1, 6)
#                        a_sp3c = (a.GetAtomicNum() == 6 and
#                                  a.GetHybridization() == Chem.HybridizationType.SP3 and
#                                  not a.IsInRing())
#                        o_sp3c = (o.GetAtomicNum() == 6 and
#                                  o.GetHybridization() == Chem.HybridizationType.SP3 and
#                                  not o.IsInRing())
#                        if (a_het and o_sp3c) or (a_sp3c and o_het):
#                            unit.add(oi)
#                            new_f.add(oi)
#            frontier = new_f
#        return unit
#
#    @staticmethod
#    def _ring_system_atoms(mol, start_idx, mac_set):
#        """Extract connected ring system atoms."""
#        ri = mol.GetRingInfo()
#        rings = [set(r) for r in ri.AtomRings()]
#        pool = [r for r in rings if r != mac_set]
#        seeds = [r for r in pool if start_idx in r]
#        if not seeds: return {start_idx}
#        atoms, visited = set(), set()
#        queue = list(seeds)
#        while queue:
#            r = queue.pop(0)
#            key = tuple(sorted(r))
#            if key in visited: continue
#            visited.add(key)
#            atoms |= r
#            for other in pool:
#                ok = tuple(sorted(other))
#                if ok in visited: continue
#                if (r & other) - mac_set:
#                    queue.append(other)
#        atoms -= mac_set
#        return atoms
#    
#    def get_macrocycle_ring_smiles_nonstripped(self):
#        """
#        Macrocycle Ring SMILES (Non-stripped)
#        
#        Extract the non-stripped macrocycle ring SMILES for each molecule.
#        """
#        ring_smiles_nonstripped = []
#        for mol in tqdm(self.ring_mol):
#            macrocycle_ring_smiles_nonstripped = Chem.MolToSmiles(mol)
#            ring_smiles_nonstripped.append(macrocycle_ring_smiles_nonstripped)
#        return ring_smiles_nonstripped
#    
#    def get_murcko_scaffold_smiles(self):
#        """
#        Murcko Scaffold SMILES
#        
#        Get Murcko scaffold SMILES for each molecule.
#        The Murcko scaffold is the core structure obtained by removing
#        side chains while retaining all ring systems and linkers.
#        """
#        murcko_scaffold_smiles = []
#        for mol in tqdm(self.mols):
#            # Skip invalid molecules
#            if mol is None:
#                murcko_scaffold_smiles.append(None)
#                continue
#            # Get scaffold directly from RDKit
#            scaffold = MurckoScaffold.GetScaffoldForMol(mol)
#            scaffold_smiles = Chem.MolToSmiles(scaffold)
#            murcko_scaffold_smiles.append(scaffold_smiles)
#        return murcko_scaffold_smiles
#
#    def get_generic_murcko_scaffold_smiles(self):
#        """
#        Generic Murcko Scaffold SMILES
#        
#        Get generic Murcko scaffold SMILES for each molecule.
#        The generic scaffold replaces all atoms with carbon and all
#        bonds with single bonds, representing only the topological skeleton.
#        """
#        generic_murcko_scaffold_smiles = []
#        for mol in tqdm(self.mols):
#            # Skip invalid molecules
#            if mol is None:
#                generic_murcko_scaffold_smiles.append(None)
#                continue
#            # Get scaffold and make it generic
#            scaffold = MurckoScaffold.GetScaffoldForMol(mol)
#            generic_scaffold = MurckoScaffold.MakeScaffoldGeneric(scaffold)
#            generic_scaffold_smiles = Chem.MolToSmiles(generic_scaffold)
#            generic_murcko_scaffold_smiles.append(generic_scaffold_smiles)
#        return generic_murcko_scaffold_smiles
    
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
        alpha_atoms_smiles = self.get_macrocycle_alpha_atoms_smiles()

        #attached_smiles = self.get_attached_groups()
        #ring_smiles_nonstripped = self.get_macrocycle_ring_smiles_nonstripped()
        #murcko_scaffolds = self.get_murcko_scaffold_smiles()
        #generic_scaffolds = self.get_generic_murcko_scaffold_smiles()
        
        # Create DataFrame with original SMILES and all onion layers
        onion_df = pd.DataFrame({
            'SMILES': self.smiles,
            'Macrocycle_Ring_SMILES': ring_smiles,
            'Macrocycle_Peripheral_SMILES': peripheral_smiles,
            'Macrocycle_Alpha_Atoms_SMILES': alpha_atoms_smiles,
            #'Attached_Groups_SMILES': attached_smiles,
            #'Macrocycle_Ring_SMILES_Nonstripped': ring_smiles_nonstripped,
            #'Murcko_Scaffold_SMILES': murcko_scaffolds,
            #'Generic_Murcko_Scaffold_SMILES': generic_scaffolds,
        
        })
        
        return onion_df
