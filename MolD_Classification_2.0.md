# Molecular Descriptor list for Macrocycle Wizard Demo 2.0

Note: 

The original ID of each Molecular Descriptors were kept

**~~Delete_MolD~~: MolDs that no longer needed in the new version**

**<font color=Blue>Blue_MolDs: New Molecular Descriptors Tempt to do Added to the new version </font>**

## Section I. Basic MolDs

### Group A. Basic MolDs

- `A01_molecular_weights` to `A06_Num_Rotatable_Bonds`: 4 Lipinski and 2 Veber's molecular descritops.
- `A07_ring_sizes`: The max macrocycle ring size in the MC
- `A08_Kier_index`: Kier's flexibility index, as know as Phi or Φ. See more on [Kier's et al.,1997](https://onlinelibrary.wiley.com/doi/abs/10.1002/qsar.19890080307)
  
## Section II. Macrocycle Specific MolDs

### Group B: Macrocycle Ring Structural MolDs

- `B07_Normalised_Ring_Sizes`: Ring size normalized by total heavy atom count
- `B09_Macrocycle_Fsp3`: Fraction of sp³ hybridized carbon atoms in the macrocycle
- `B06_Ring_Chiral_Centers_Normalised`:Count of carbon atoms in the main MC ring that are chiral centers, normalized for overall ring size
-  `B10_rComplxC`: Ring complexity index (carbon-based)
-  `E28_rComplxHet`: Ring complexity index considering heteroatoms
- `B07_Normalised_Ring_Sizes`: Ring size normalized by total heavy atom count
- `B05_macrocycle_amide_ratios`: ≤ 0.7 is nonpeptidic macrocycle 

### Group C: Macrocycle Heteroatom MolDs

- `B08_Ring_Heteros_Normalised`: Ratio of heteroatoms in the ring to ring size
- `B01_free_amide_counts` to `B05_macrocycle_amide_ratios`: MolD related to the molecular amide bonds. Please check the definition in the Supplementary information of [Feng et al., 2025](https://www.nature.com/articles/s41597-024-04302-z)
    - `B01_free_amide_counts`
    - `B02_sub_amide_counts`
    - `B03_overall_amide_counts`
    - `B04_macrocycle_free_amide_ratios`
- `E01_Ring_Oxygens_Normalised`
- `E03_Ring_Nitrogens_Normalised`
- `E05_Ring_Sulfurs_Normalised`
- `E11_Ring_Nitrogens_over_Oxygens`
- ~~`E07_Ring_Phosphorus_Normalised`~~
- ~~`E09_Ring_Selenium_Normalised`~~
- ~~`E11_Ring_Nitrogens_over_Oxygens`~~
- <font color=Blue>`Other_Ring_Heteroatom`: Ring heteroatom other than N,O,S</font>

### Group D: Macrocycle Fragment Structural MolDs

- `D08_Substituent_Fsp3`: Fraction of sp³ carbons in substituents
- `D14_Sub_Flexibility_Fraction`: Measure of substituent flexibility
- `D15_Sub_RigidB`: Count of rigid bonds connecting ring to substituents
- `D01_Num_Large_Substituents`: Number of substituents with ≥5 heavy atoms
- `D02_Num_Small_Substituents`: Number of substituents with 2-4 heavy atoms
- `D03_Normalised_Sub_HAs`: Ratio of substituent heavy atoms to total heavy atoms
- `D04_Normalised_Num_Sub_MRSs`: Ratio of substituent count to macrocycle ring size
- `D05_Normalised_Num_Periph_MRSs`: Ratio of peripheral atoms to macrocycle ring size
- `D09` to `D13`: Statistical measures of substituent size (max, min, mean, StdDev, CV)
- `D16` to `D20`: Statistical measures of gap sizes between substituted positions(max, min, mean, StdDev, CV)

### Group E: Macrocycle Fragment Heteroatom MolDs
- `E26_SubHetero_over_SubHA`
- `E27_PeriphHetero_over_PeriphHA`
- `D06_Ratio_Sub_N_to_Os` to `D07_Ratio_Periph_N_to_Os`: Nitrogen:oxygen ratios in substituents/peripherals
- `E12_SubO_over_SubHA`
- `E13_PeriphO_over_PeriphHA`
- `E20_SubN_over_SubHA`
- `E21_PeriphN_over_PeriphHA`
- `SubS_over_SubHA`:<font color=Blue>S</font>
- `PeriphS_over_PeriphHA`:<font color=Blue>S</font>
- `E14_SubF_over_SubHA`
- `E15_PeriphF_over_PeriphHA`
- `E16_SubCl_over_SubHA`
- `E17_PeriphCl_over_PeriphHA`
- ~~`E18_SubBr_over_SubHA`~~
- ~~`E19_PeriphBr_over_PeriphHA`~~
- ~~`E22_SubP_over_SubHA`~~
- ~~`E23_PeriphP_over_PeriphHA`~~
- ~~`E24_SubSe_over_SubHA`~~
- ~~`E25_PeriphSe_over_PeriphHA`~~

### Group F: Ring Interaction Descriptors
- `G01_Spiro_atom_Normalised`: Ratio of spiro atoms to ring size. We here by define Spiro atom as the shared **atom** for both the **Macrocycle ring** and **another ring**. i.e., These two ring linked with each other directly by **one** single ring.
  
- `G02_Fused_bond_Normalised`: Ratio of fused bonds to ring size.We here by define Fused bonds as the shared **bond** for both the **Macrocycle ring** and **another ring**. i.e., These two ring linked with each other directly by **one** single bond (two neighbour atoms).
  
- `G03_Bridgehead_atoms_Normalised`: Ratio of bridgehead atoms to ring size.In RDKit,calculation of Bridgehead_atoms is provide. We use the the function directly. However, if the Bridgehead_atoms is in the MC ring is hard to detect, so we use the **Total Bridgehead_atoms - Fragment Bridgehead_atoms**
  
- `G04_Bridge_Rings_Normalised`: Ratio of bridge rings to ring size.  Define Bridge Ring as:i) A ring that has three or more atoms in common with the main ring (MC) ii) A ring that has two atoms in common with the main ring, but the two atoms are not adjacent on the main ring
  
- `G05_Bridge_Atoms_Normalised`: Ratio of bridge atoms to ring size.
  
- `G06_Restricted_Fraction`: Fraction of macrocycle bonds with restricted rotation.Count of bonds in the macrocycle that are rigidified:
    - Bonds that are part of a ring fusion
    - Bridge bonds
    - Amide bonds
    -  Double, triple and aromatic bonds

### Group F: Macrocycle Topological and connectivity descriptors

- `H02_Weiner_Ring`: Weiner Index, a topological MolD that describe the molecular(macrocyclic ring) size 
- `H04_Harary_Ring`: Harary Number, describing the atom distance inside the molecular(macrocyclic ring).A topological measurement of molecular compactness.
- `H06_Balaban_Ring`: a topological molecular descriptor which can distinguish different molecular structures even with high similarity and can be used as a tool for QSAR model in drug design.
-  `H08_BertzCT_Ring`: a topological measurement of molecular complexity.
- `H10_Xu_Ring`: Express a molecular with hydrogen-depleted graph based on the adjacency matrix **A** and the distance matrix **D**, which is considered to be a useful parameter in the QSPR/QSAR studies49.


## Section III: General MolDs

### Group G: Other MolD about the overall macrocycle compound

- `C01_heavy_atom_counts`: The number of Heavy atoms
- `C02_C_count`  Counts C
- ~~`C03_N_count, C04_O_count, C05_S_count, C06_P_count`~~
- `C07_ring_count`: Total number of rings in the molecule
- `C08_aromatic_ring_count`: Number of aromatic rings
- `C09_charged_atom_count`: Number of atoms with formal charges
- `C10_net_charge`: Overall molecular charge
- `C11_fraction_sp3_carbons`: Fraction of sp³ hybridized carbon atoms
- `C13_Chiral_Centers_Normalised`: Number of chiral centers normalized by heavy atom count
- `C14_Heteroatoms_Normalised`: Ratio of heteroatoms to total heavy atoms
- `C15_Degree_of_Unsaturation`: Number of rings plus double bonds in the molecule. (Details [Viarengo-Baker et al., 2021](https://pubs.rsc.org/en/content/articlelanding/2021/sc/d0sc05788f))
- `C16_Hydrophilic_index`: Measure of overall hydrophilicity (Details: [Cao et al., 2013](https://academic.oup.com/bioinformatics/article/29/8/1092/233093))

### Group H: 
- `C12_Ratio_Total_N_to_Os`: Ratio of nitrogen to oxygen atoms
- `E02_Total_Oxygens_Normalised`
- `E04_Total_Nitrogens_Normalised`
- `E06_Total_Sulfurs_Normalised`
- `E08_Total_Phosphorus_Normalised`
- ~~`E10_Total_Selenium_Normalised`~~
- `Total_Other`: <font color=Blue>Total Num of other Heteroatoms</font>

### Group I: Common Functional Group Counts
- `F01_Num_Secondary_or_Tertiary_Amides` to `F20_Num_guanidines`: Count Most Common Functional Groups in Bioactive Molecules according to [Ertl et al.,2020 ](https://pubs.acs.org/doi/10.1021/acs.jmedchem.0c00754)

- `Popular_Ring`:  <font color=Blue>Count the most popular ring system according to [Ertl et al.,2025](https://www.sciencedirect.com/science/article/pii/S0223523425009432)</font>

- `F22_PAINS_Count`: Count of Pan Assay Interference Compounds substructures ([PAINS](https://pubs.acs.org/doi/10.1021/jm901137j)).
- `F23_Brenk_Count`: Count of [Brenk filter](https://chemistry-europe.onlinelibrary.wiley.com/doi/10.1002/cmdc.200700139)  matches(undesirable PK/toxicity substructures)
- `F24_NIH_Count`: Count of [NIH filter](https://pubs.rsc.org/en/content/articlelanding/2015/ob/c4ob02287d) matches (reactive/excluded functional groups)

### Group J: Topological and connectivity descriptors.

- `H01_Weiner` : Weiner Index, a topological MolD that describe the molecular(macrocyclic ring) size 
- `H03_Harary` : Harary Number, describing the atom distance inside the molecular(macrocyclic ring).A topological measurement of molecular compactness.
- `H05_Balaban` : a topological molecular descriptor which can distinguish different molecular structures even with high similarity and can be used as a tool for QSAR model in drug design.
- `H07_BertzCT`  a topological measurement of molecular complexity.
- `H09_Xu` : Express a molecular with hydrogen-depleted graph based on the adjacency matrix **A** and the distance matrix **D**, which is considered to be a useful parameter in the QSPR/QSAR studies49.
- `H11_Petitjean`: a shape measurement to describe if the molecular shape is a ring or acyclic.
- `H12_Zagreb1` and `H13_Zagreb2`:  Describing Molecular connectivity: Zagreb index with order 1 (ZM1) - reflects the degree of branching of a molecule based on vertex degrees. Zagreb index with order 2 (ZM2) - takes into account the connectivity of adjacent atoms 

### <font color=Blue>Group K: Scaffold Keys</font>

Ref: <font color=Blue>Identification of bioisosteric scaffolds using scaffold keys
(https://chemrxiv.org/engage/chemrxiv/article-details/60c7558aee301c5479c7b1be)</font>

### ~~Group L: pKa related MolD~~
~~This group used the package [MolGpka](https://github.com/Xundrug/MolGpKa), published by [Pan et al., 2021](https://pubs.acs.org/doi/10.1021/acs.jcim.1c00075). Though the prediction model have already be trained, the GNN models requires a large computional source so this was calculated in a separated Jupyter Notebook on Google Colab.Not in the main Python script~~

- `I01_acid_count` and `I02_base_count`: ~~The number of acid/base centre~~
- `I03_most_acidic` and `I04_most_basic` : ~~The pKa of the most acid/base centre. If the number of acid/base centre is 0, then return 14.~~