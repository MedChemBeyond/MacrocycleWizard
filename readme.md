# Macrocycle Wizard, a Powerful Tool for Macrocyclic Molecular Descriptor Calculation 

Author: Qiushi Feng (冯秋实), from [MedChem beyond lab](https://www.cassmedchem.unito.it) at UniTo, Italy🇮🇹. 

🇪🇺This project has received funding from the European Union´s HORIZON-MSCA-2023-DN-01 under Grant Agreement 101168916.

Last Update : **October 13th, 2025** ; Currect Version: **Demo 2.0**

### What's New in this Update?

- Re-organised the package strutures 
- Re-selected the molecular descriptors to include
- Add 'Highlight MC Ring' in Figure Creator
- Remove pKa calculation part. 


## Important Notice ⚠️  
Please notice  that this python script is for **internal use only**. It is NOT ❌ ready for publish yet.

## Introdcution 
This **open-source** and **free** python package allow users to calculate molecular descriptors (MolDs) for macrocyclic compounds(MC). This will help users to identify and classify different kinds of macrocycle compounds. And it can also help for machine learning model for MC properties. The package mainly include three sections, including MolDs calculator, Macrocycle Onion Analyser, which is a hierarchical macroccycle structure study tool and figure creator. 

### MolDs

In order to describe a MC as comprehensive as possible, we purpose  **151** MolDs. The **151** MolDs including basic descritors (Group A, 1 group), macorcycle specific descritors (Group B-G, 6 groups) and general descriptors (Group H-K, 4 groups). Most of them are inspired from [Viarengo-Baker et al., 2021](https://pubs.rsc.org/en/content/articlelanding/2021/sc/d0sc05788f), [Cao et al., 2013](https://academic.oup.com/bioinformatics/article/29/8/1092/233093),[Ertl et al., 2020](https://pubs.acs.org/doi/10.1021/acs.jmedchem.0c00754), [Ertl et al., 2025](https://www.sciencedirect.com/science/article/pii/S0223523425009432) and [Ertl et al., 2021](https://chemrxiv.org/engage/chemrxiv/article-details/60c7558aee301c5479c7b1be).

#### Basic Descriptors
- **Group A** :Basic Descriptors: Linpinski, Veber and Macrocycle Ring Size and Kier's Index

#### Macrocycle Specific Descriptors 
- **Group B** :Macrocycle Ring Structural Descriptors
- **Group C**: Macrocycle Ring Heteroatoms Descriptors
- **Group D**: Macrocycle Fragment Structural Descriptors
- **Group E**: Macrocycle Fragment Heteroatoms Descriptors
- **Group F**: The Ring interactions with the MC RINGs related molecular descriptors.
- **Group G**: Macrocycle Ring Topological and Connectivity Descriptors

#### General Molecular Descriptors

- **Group H**: General Macrocyclic Compound Descriptors
- **Group I**: General Macrocyclic Compound Heteroatoms Descriptors
- **Group J**: Number of Common Functional Groups and Rings in General Macrocyclic Compound
- **Group K**: Topological and Connectivity Descriptors of General Macrocyclic Compound

The details for each MolDs can be found below. 


## Installation


### Option 1: Install from Source

You can also install the package directly from the source code:

```bash
git clone https://github.com/MedChemBeyond/MacrocycleWizard.git
cd MacrocycleWizard
pip install -e .
```


### Requirements

MacrocycleWizard requires Python 3.7 or newer, please refer to requirements.txt:


## Usage Guide

### Working with Jupyter Notebooks

MacrocycleWizard works smoothly in Jupyter Notebooks. See the provided `Example.ipynb`  for a complete demonstration. We recommend you try this notebook first to ensure the environment setup is ready.You can also refer it to make your own python project accroding this example notebook.


## MolD Explainations

### Basic Descriptors
#### Group A：Basic Descriptors
- `A01_molecular_weights` to `A06_Num_Rotatable_Bonds`: Lipinski and Veber's molecular descritops.
- `A07_ring_sizes`: The max macrocycle ring size in the MC
- `A08_Kier_index`: Kier's flexibility index, as know as Phi or Φ. See more on [Kier's et al.,1997](https://onlinelibrary.wiley.com/doi/abs/10.1002/qsar.19890080307)

### Macrocycle Specific Descriptors
#### Group B: Macrocycle Ring Structural Descriptors
- `B01_Normalised_Ring_Size`: Ring size normalised by total heavy atom count
- `B02_Macrocycle_Fsp3`: Fraction of sp³ hybridised carbon atoms in the macrocycle
- `B03_Ring_Chiral_Centers_Normalised`:Count of atoms in the main MC ring that are chiral centers, normalized for overall ring size
- `B04_rComplxC`:Carbon-based Ring complexity index. See details in [Supplementary files of Viarengo-Baker et al., 2021](https://www.rsc.org/suppdata/d0/sc/d0sc05788f/d0sc05788f1.pdf)
- `B05_rComplxHet`: Ring complexity index considering all atoms. See details in [Supplementary files of Viarengo-Baker et al., 2021](https://www.rsc.org/suppdata/d0/sc/d0sc05788f/d0sc05788f1.pdf)
- `B06_Macrocycle_Amide_Ratio`:A relevant and intuitive descriptor of the peptidic nature of macrocycles. See details in [Feng et al., 2025](https://www.nature.com/articles/s41597-024-04302-z)
- `B07_Num_Other_Macrocycle`: The number of macrocycle ring other than the lagrest macrocycle ring.
- `B08_Num_Exocyclic_Atom`: The number of the atoms connected by multiple bonds to the main macrocycle ring.

#### Group C: Macrocycle Ring Heteroatoms Descriptors
- `C01_Ring_Hetero_Normalised`
- `C02_Ring_Oxygens_Normalised`,`C03_Ring_Nitrogens_Normalised`,`C04_Ring_Sulfurs_Normalised`: Number of O, N, S atoms in the macrocycle ring normalised by the macrocycle ring size.
- `C05_Ring_Nitrogens_over_Oxygens`:Ratio of N to O atoms in the macrocycle ring.
- `C06_Free_Amide_Count`,`C07_Sub_Amide_Count`,`C08_Overall_Amide_Count`,`C09_Macrocycle_Free_Amide_Ratio`:Please check the definition in [Supplementary information of Feng et al., 2025](https://static-content.springer.com/esm/art%3A10.1038%2Fs41597-024-04302-z/MediaObjects/41597_2024_4302_MOESM1_ESM.docx)
  

#### Group D: Macrocycle Fragment Structural Descriptors
- `D01_Substituent_Fsp3`:Fraction of sp³ carbons in substituents
- `D02_Sub_Flexibility_Fraction`:Measure of substituent flexibility
- `D03_Frag_RigidB`:Count of rigid bonds connecting ring to substituents
- `D04_Num_Large_Substituents`:Number of substituents with ≥5 heavy atoms
- `D05_Num_Small_Substituents`:Number of substituents with 2-4 heavy atoms
- `D06_Normalised_Sub_HA`:Ratio of substituent heavy atoms to total heavy atoms
- `D07_Normalised_Num_Sub_MRS`:Ratio of substituent count to macrocycle ring size
- `D08_Normalised_Num_Periph_MRS`:Ratio of peripheral atoms to macrocycle ring size
- `D09_Max_Substituent_Size`,`D10_Min_Substituent_Size`,`D11_Mean_Substituent_Size`,`D12_Substituent_Size_StdDev`, `D13_Substituent_Size_CV`:Statistical measures of substituent size (max, min, mean, StdDev, CV)
- `D14_Max_Gap_Size`,`D15_Min_Gap_Size`,`D16_Mean_Gap_Size`,`D17_Gap_Size_StdDev`,`D18_Gap_Size_CV`:Statistical measures of gap sizes between substituted positions(max, min, mean, StdDev, CV)
  
![image](https://github.com/MedChemBeyond/MacrocycleWizard/readme_img/1.png)


#### Group E: Macrocycle Fragment Heteroatoms Descriptors
- `E01_SubHetero_over_SubHA`: Ratio of the number of heteroatoms in substituent over the overall heavy atoms in substituent
- `E02_PeriphHetero_over_PeriphHA`: Ratio of the number of heteroatoms in peripheral over the overall heavy atoms in peripheral
- `E03_Ratio_Sub_N_to_O`
- `E04_Ratio_Periph_N_to_O`
- `E05_SubO_over_SubHA`
- `E06_PeriphO_over_PeriphHA`
- `E07_SubN_over_SubHA`
- `E08_PeriphN_over_PeriphHA`
- `E09_SubP_over_SubHA`
- `E10_PeriphP_over_PeriphHA`
- `E11_SubS_over_SubHA`
- `E12_PeriphS_over_PeriphHA`
- `E13_SubF_over_SubHA`
- `E14_PeriphF_over_PeriphHA`
- `E15_SubCl_over_SubHA`
- `E16_PeriphCl_over_PeriphHA`

#### Group F: The Ring interactions with the MC RINGs related molecular descriptors.
- `F01_Spiro_atom_Normalised`
- `F02_Fused_bond_Normalised`
- `F03_Bridgehead_atoms_Normalised`
- `F04_Bridge_Rings_Normalised`
- `F05_Bridge_Atoms_Normalised`
- `F06_Restricted_Fraction`

#### Group G: Macrocycle Ring Topological and Connectivity Descriptors
- `G01_Weiner_Ring`
- `G02_Harary_Ring`
- `G03_Balaban_Ring`
- `G04_BertzCT_Ring`
- `G05_Xu_Ring`

### General Molecular Descriptors
#### Group H: General Macrocyclic Compound Descriptors
- `H01_heavy_atom_count`
- `H02_Num_Carbon_Atoms`
- `H03_Num_Exocyclic_Atoms`
- `H04_Num_atoms_at_least_two_connected_atoms_have_more_than_two_connections`
- `H05_Num_atoms_in_conjugated_rings`
- `H06_Num_bonds`
- `H07_Num_bonds_with_at_least_three_connections_on_both_atoms`
- `H08_num_of_rings`
- `H09_num_of_aromatic_rings`
- `H10_Num_of_Hetero_Rings`
- `H11_Num_Simple_Rings`
- `H12_Num_Ring_Systems`
- `H13_Num_Charged_Atoms`
- `H14_Net_Charge`
- `H15_fraction_sp3_carbons`
- `H16_Chiral_Centers_Normalised`
- `H17_Degree_of_Unsaturation`
- `H18_Hydrophilic_index`

#### Group I: General Macrocyclic Compound Heteroatoms Descriptors
- `I01_Heteroatoms_Normalised`
- `I02_Ratio_Total_N_to_O`
- `I03_Total_Oxygens_Normalised`
- `I04_Total_Nitrogens_Normalised`
- `I05_Total_Sulfurs_Normalised`
- `I06_Total_Phosphorus_Normalised`
- `I07_Num_Other_Heteroatom_Normalised`
- `I08_Num_heteroatoms_with_more_than_two_connections`
- `I09_Num_carbon_atoms_connected_to_at_least_two_heteroatoms`
- `I10_Num_bonds_connecting_two_heteroatoms`
- `I11_Num_carbon_carbon_bonds_each_carbon_with_heteroatom`

#### Group J: Number of Common Functional Groups and Rings in General Macrocyclic Compound
- `J01_PAINS_Count`
- `J02_Brenk_Count`
- `J03_NIH_Count`
- `J04_Num_Alkyl_Groups`
- `J05_Num_ethers`
- `J06_Num_tertiary_amines`
- `J07_Num_secondary_amines`
- `J08_Num_aliphatic_alcohols`
- `J09_Num_carboxylic_acids`
- `J10_Num_aromatic_carbonyls`
- `J11_Num_aromatic_hydroxyls`
- `J12_Num_sulfonamides`
- `J13_Num_aromatic_amines`
- `J14_Num_aliphatic_amines`
- `J15_Num_esters`
- `J16_Num_alkenes`
- `J17_Num_ketones`
- `J18_Num_ureas`
- `J19_Num_thioethers`
- `J20_Num_nitriles`
- `J21_Num_carbamates`
- `J22_Num_sulfones`
- `J23_Num_guanidines`
- `J24_Pyranose_Count`
- `J25_Benzene_Count`
- `J26_Pyridine_Count`
- `J27_Piperidine_Count`
- `J28_Piperazine_Count`
- `J29_Indole_Count`
- `J30_Pyrrolidine_Count`
- `J31_Pyridazine_Count`
- `J32_Imidazole_Count`
- `J33_Cyclohexane_Count`
- `J34_Pyrazole_Count`
- `J35_Cyclopropane_Count`
- `J36_Quinoline_Count`
- `J37_Thiazole_Count`
- `J38_Naphthalene_Count`
- `J39_Morpholine_Count`
- `J40_Thiophene_Count`
- `J41_Tetrahydropyran_Count`
- `J42_Benzimidazole_Count`
- `J43_Triazole_124_Count`
- `J44_Tetrahydrofuran_Count`

#### Group K: Topological and Connectivity Descriptors of General Macrocyclic Compound
- `K01_Weiner`
- `K02_Harary`
- `K03_Balaban`
- `K04_BertzCT`
- `K05_Xu`
- `K06_Petitjean`
- `K07_Zagreb1`
- `K08_Zagreb2`


===========Older Version============
  
### Group B

- `B01_free_amide_counts` to `B05_macrocycle_amide_ratios`: MolD related to the molecular amide bonds. Please check the definition in the Supplementary information of [Feng et al., 2025](https://www.nature.com/articles/s41597-024-04302-z)
- `B06_Ring_Chiral_Centers_Normalised`:Count of carbon atoms in the main MC ring that are chiral centers, normalized for overall ring size
- `B07_Normalised_Ring_Sizes`: Ring size normalized by total heavy atom count
- `B08_Ring_Heteros_Normalised`: Ratio of heteroatoms in the ring to ring size
- `B09_Macrocycle_Fsp3`: Fraction of sp³ hybridized carbon atoms in the macrocycle
- `B10_rComplxC`: Ring complexity index (carbon-based)

### Group C: Overall Molecular Composition
- `C01_heavy_atom_counts`: The number of Heavy atoms
- `C02_C_count` to `C06_P_count`: Counts of specific atoms (C, N, O, S, P)
- `C07_ring_count`: Total number of rings in the molecule
- `C08_aromatic_ring_count`: Number of aromatic rings
- `C09_charged_atom_count`: Number of atoms with formal charges
- `C10_net_charge`: Overall molecular charge
- `C11_fraction_sp3_carbons`: Fraction of sp³ hybridized carbon atoms
- `C12_Ratio_Total_N_to_Os`: Ratio of nitrogen to oxygen atoms
- `C13_Chiral_Centers_Normalised`: Number of chiral centers normalized by heavy atom count
- `C14_Heteroatoms_Normalised`: Ratio of heteroatoms to total heavy atoms
- `C15_Degree_of_Unsaturation`: Number of rings plus double bonds in the molecule. (Details [Viarengo-Baker et al., 2021](https://pubs.rsc.org/en/content/articlelanding/2021/sc/d0sc05788f))
- `C16_Hydrophilic_index`: Measure of overall hydrophilicity (Details: [Cao et al., 2013](https://academic.oup.com/bioinformatics/article/29/8/1092/233093))

### Group D: Substituent Descriptors
- `D01_Num_Large_Substituents`: Number of substituents with ≥5 heavy atoms
- `D02_Num_Small_Substituents`: Number of substituents with 2-4 heavy atoms
- `D03_Normalised_Sub_HAs`: Ratio of substituent heavy atoms to total heavy atoms
- `D04_Normalised_Num_Sub_MRSs`: Ratio of substituent count to macrocycle ring size
- `D05_Normalised_Num_Periph_MRSs`: Ratio of peripheral atoms to macrocycle ring size
- `D06_Ratio_Sub_N_to_Os` to `D07_Ratio_Periph_N_to_Os`: Nitrogen:oxygen ratios in substituents/peripherals
- `D08_Substituent_Fsp3`: Fraction of sp³ carbons in substituents
- `D09` to `D13`: Statistical measures of substituent size (max, min, mean, StdDev, CV)
- `D14_Sub_Flexibility_Fraction`: Measure of substituent flexibility
- `D15_Sub_RigidB`: Count of rigid bonds connecting ring to substituents
- `D16` to `D20`: Statistical measures of gap sizes between substituted positions(max, min, mean, StdDev, CV)

### Group E: Heteroatom Distribution
- `E01` to `E10`: Normalized counts of specific heteroatoms (O, N, S, P, Se) in ring/total structure
- `E11_Ring_Nitrogens_over_Oxygens`: Ratio of N to O atoms in the macrocycle ring
- `E12` to `E27`: Ratios of specific heteroatoms in **substituents** and **peripheral** groups
- `E28_rComplxHet`: Ring complexity index considering heteroatoms

### Group F: Functional Group Counts
- `F01_Num_Secondary_or_Tertiary_Amides` to `F20_Num_guanidines`: Count Most Common Functional Groups in Bioactive Molecules according to [Ertl et al.](https://pubs.acs.org/doi/10.1021/acs.jmedchem.0c00754)
  
- `F22_PAINS_Count`: Count of Pan Assay Interference Compounds substructures ([PAINS](https://pubs.acs.org/doi/10.1021/jm901137j)).
- `F23_Brenk_Count`: Count of [Brenk filter](https://chemistry-europe.onlinelibrary.wiley.com/doi/10.1002/cmdc.200700139)  matches(undesirable PK/toxicity substructures)
- `F24_NIH_Count`: Count of [NIH filter](https://pubs.rsc.org/en/content/articlelanding/2015/ob/c4ob02287d) matches (reactive/excluded functional groups)

### Group G: Ring Interaction Descriptors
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

### Group H: Topological MolD

💡 **In this group of MolDs, we calculated the MolD by the package [PyBioMed](https://github.com/gadsbyfly/PyBioMed), the details can be found [here](https://www.researchgate.net/publication/235919348_manual_for_chemopy).**

- `H01_Weiner` and `H02_Weiner_Ring`: Weiner Index, a topological MolD that describe the molecular(macrocyclic ring) size 
- `H03_Harary` and `H04_Harary_Ring`: Harary Number, describing the atom distance inside the molecular(macrocyclic ring).A topological measurement of molecular compactness.
- `H05_Balaban` and `H06_Balaban_Ring`: a topological molecular descriptor which can distinguish different molecular structures even with high similarity and can be used as a tool for QSAR model in drug design.
- `H07_BertzCT` and `H08_BertzCT_Ring`: a topological measurement of molecular complexity.
- `H09_Xu` and `H10_Xu_Ring`: Express a molecular with hydrogen-depleted graph based on the adjacency matrix **A** and the distance matrix **D**, which is considered to be a useful parameter in the QSPR/QSAR studies49.
- `H11_Petitjean`: a shape measurement to describe if the molecular shape is a ring or acyclic.
- `H12_Zagreb1` and `H13_Zagreb2`:  Describing Molecular connectivity: Zagreb index with order 1 (ZM1) - reflects the degree of branching of a molecule based on vertex degrees. Zagreb index with order 2 (ZM2) - takes into account the connectivity of adjacent atoms 


### Group I
This group used the package [MolGpka](https://github.com/Xundrug/MolGpKa), published by [Pan et al., 2021](https://pubs.acs.org/doi/10.1021/acs.jcim.1c00075). Though the prediction model have already be trained, the GNN models requires a large computional source so this was calculated in a separated Jupyter Notebook on Google Colab.Not in the main Python script

- `I01_acid_count` and `I02_base_count`: The number of acid/base centre
- `I03_most_acidic` and `I04_most_basic` : The pKa of the most acid/base centre. If the number of acid/base centre is 0, then return 14.

### Group J
- `J01_ring_smiles` and `J02_peripheral_smiles_list`: Please check the definition of '**Ring**' and '**Peripheral**' on [Viarengo-Baker et al., 2021](https://pubs.rsc.org/en/content/articlelanding/2021/sc/d0sc05788f)
- `J03_macrocycle_ring_smiles_nonstripped` : Macrocycle ring and the first substitutional fragment attached to the ring, regardless if it is a peripheral atom (HA = 1) or subsitution (HA >= 2).
- `J04_Murcko_Scaffold_SMILES` and `J05_Generic_Murcko_Scaffold_SMILES`: The SMILES of Murcko Scaffold.

![image](https://github.com/MedChemBeyond/Code2Use/blob/master/Macrocycle_MolD/GroupJ.png)
## Common Problems and Solutions

### "ModuleNotFoundError" Error

This means a Python library is missing. Run this command to install it in **Terminal (MacOS)** or **Command Prompt (Windows)**:

```
pip install missing_library_name
```

Example: `pip install molvs`

### Script Runs Slowly

Please notice that the  process of finding macrocycle ring might be time-consuming. The script uses tqdm to show progress. It may take time for many molecules. You can use fewer molecules for testing. Or use a more powerful computer if possible.


### How to Use Different Input File Formats

If your molecule data is not in CSV format, change the data reading part at the start. For txt files:

```python
import pandas as pd
sample_data = pd.read_txt('your_file.txt')
```

### The symbols is not Shown Correctly in the Output File

If symbols, **like the unit Å (Ångström, 10<sup>−10</sup> m)**, are not shown correctly in the output CSV file, please check that the encoding is set as `utf_8_sig` in both import and export lines.

✅ Correct encoding:
```python
result_df.to_csv("your_file_name.csv", encoding='utf_8_sig')
```

❌ Wrong encoding:
```python
result_df.to_csv("your_file_name.csv")
```

❌ Wrong encoding:
```python
result_df.to_csv("your_file_name.csv", encoding='utf-8')
```

### Terminal zsh:killed

This might caused by low memory on your device. According tp our experience, **16GB** of memory is needed for calculating **35,000 MCs**. Please consider using a more powerful computer or separate the large dataset. 


### ValueError: max() arg is an empty sequence

```
ValueError: max() arg is an empty sequence
```
This means there is at least one compounds that has no ring at all. Please check the data.

## Contact
If you have any question, please 📧 Email [Qiushi Feng](mailto:qiushi.feng@unito.it)

## Acknowlegment 
Qiushi Feng would like to thank [Saw Simeon](https://www.linkedin.com/in/sawsimeon/) for his contribution in this project. 
