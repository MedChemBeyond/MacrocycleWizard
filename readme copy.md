# Macrocycle 2D Molecular Descriptors (MolD) Python Script
Author: Qiushi Feng (冯秋实), from [MedChem beyond lab](https://www.cassmedchem.unito.it) at UniTo, Italy🇮🇹. 

Last Update : **2025-06-23**

### What's New in this Update?

- Update the function group (Group F)descriptors. In the new version, users can count FG that **more common in bioactive molecules** instead of general FG we learned in the first organic chemistry class.
- Optimise the selection of topological MolDs (Group H). Represnetative MolDs of each endpoint like size, compactness, distance and their MolDs are selected.
- You can also make SVG figures.
- Minor fix of the error in finding macrocycle peripheral. 


## Important Notice ⚠️  
Please notice  that this python script is for **internal use only**. It is NOT ❌ ready for publish yet.

## Introdcution 
This **open-source** and **free** python script allow users to calculate MolD for macrocyclic compounds(MC) in different aspect. This will help users to identify and classify different kinds of macrocycle compounds. And it can also help for machine learning model for MC properties. 

In order to describe a MC as comprehensive as possible, we purpose  **135** MolDs, including 129 numeric and 6 script MolD respectively. The **135** MolDs are divided into **8** groups, most of them are inspired from [Viarengo-Baker et al., 2021](https://pubs.rsc.org/en/content/articlelanding/2021/sc/d0sc05788f) and [Cao et al., 2013](https://academic.oup.com/bioinformatics/article/29/8/1092/233093), inlcuding:

- **Group A** :Basic Descriptors: Linpinski, Veber and Macrocycle Ring Size and Kier's Index
- **Group B** :Descriptors Related to the Macrocycle Ring Core
- **Group C**: Other MolD about the overall macrocycle compound
- **Group D**: Regarding the Macrocycle Substituents
- **Group E**: Heteroatmos related MolD
- **Group F**: Functional Group related information
- **Group G**: The RING interactions with the MC RINGs related molecular descriptors.
- **Group H**: Topological and connectivity descriptors.
- **Group I**: pKa related MolD. Which can be calculated in  `pka_Prediction_RawinColab.ipynb`
- **Group J**: Script MolDs, mostly related to the SMILES structures about the scaffold. 

The details for each MolDs can be found below. 
![image](https://github.com/MedChemBeyond/MacrocycleWizard/blob/master/MolD.png)

## Installation



### Option 1: Install from Source

You can also install the package directly from the source code:

```bash
git clone https://github.com/MedChemBeyond/MacrocycleWizard.git
cd MacrocycleWizard
pip install -e .
```


### Requirements

MacrocycleWizard requires Python 3.7 or newer and depends on the following packages:

- numpy (>=1.20.0)
- pandas (>=1.3.5)
- rdkit (>=2022.9.5)
- tqdm (>=4.66.1)
- networkx (>=2.6.3)
- MolVS (>=0.1.1)
- PyBioMed (>=1.0)
- Pillow (>=9.4.0)
- matplotlib (>=3.5.3)
- scikit-learn (>=1.0.2)
- scipy (>=1.7.3)
- biopython (>=1.81)
- mordred (>=1.2.0)
- joblib (>=1.3.2)


## Usage Guide

### Working with Jupyter Notebooks

MacrocycleWizard works smoothly in Jupyter Notebooks. See the provided `Example.ipynb`  for a complete demonstration. We recommend you try this notebook first to ensure the environment setup is ready.

### Basic Usage

```python
# Import the MolCalculator class
from MacrocycleWizard.MolCalculator.calculator import MolCalculator

# Load your molecules (as SMILES strings)
import pandas as pd
df = pd.read_csv("your_molecules.csv")
smiles_list = df['SMILES'].tolist()

# Initialize the calculator
mc = MolCalculator(smiles_list)

# Calculate molecular properties
heavy_atom_count = mc.groupc.get_C01_heavy_atom_count()
acid_count = mc.groupi.get_I01_acid_count()

# Print results
print("Heavy atom counts:", heavy_atom_count)
print("Acid counts:", acid_count)
```

### Generating Molecule Images

```python
from MacrocycleWizard.CreateFig.image_generator import process_molecules

# Provide SMILES strings and identifiers
smiles_list = df['SMILES'].tolist()
id_list = df['ID'].tolist()  # Replace 'ID' with your identifier column name

# Generate images
process_molecules(smiles_list, id_list)
# Images will be saved to: [current_directory]/Overall_images
```


### Analyzing Macrocycle Scaffolds

```python
from MacrocycleWizard.Scaffold.scaffold import ScaffoldAnalyzer

# Initialize the scaffold analyzer
sa = ScaffoldAnalyzer(smiles_list)

# Get macrocycle ring SMILES
ring_smiles = sa.get_J01_macrocycle_ring_smiles()
print("Macrocycle ring SMILES:", ring_smiles)
```



## MolD Explainations


  
### Group B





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





### Group E: Heteroatom Distribution
- `E01` to `E10`: Normalized counts of specific heteroatoms (O, N, S, P, Se) in ring/total structure
- `E11_Ring_Nitrogens_over_Oxygens`: Ratio of N to O atoms in the macrocycle ring
- `E12` to `E27`: Ratios of specific heteroatoms in **substituents** and **peripheral** groups


### Group F: Functional Group Counts
- `F01_Num_Secondary_or_Tertiary_Amides` to `F20_Num_guanidines`: Count Most Common Functional Groups in Bioactive Molecules according to [Ertl et al.](https://pubs.acs.org/doi/10.1021/acs.jmedchem.0c00754)
  
- `F22_PAINS_Count`: Count of Pan Assay Interference Compounds substructures ([PAINS](https://pubs.acs.org/doi/10.1021/jm901137j)).
- `F23_Brenk_Count`: Count of [Brenk filter](https://chemistry-europe.onlinelibrary.wiley.com/doi/10.1002/cmdc.200700139)  matches(undesirable PK/toxicity substructures)
- `F24_NIH_Count`: Count of [NIH filter](https://pubs.rsc.org/en/content/articlelanding/2015/ob/c4ob02287d) matches (reactive/excluded functional groups)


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
Traceback (most recent call last):
  File "MC_Neo.py", line 2955, in <module>
    rdkit_featurizer = process(smiles_list)
  File "MC_Neo.py", line 410, in __init__
    self.ring_mol = [_get_macrocycle_ring_mol(mol, strip=False) for mol in tqdm(self.mols)]
  File "MC_Neo.py", line 410, in <listcomp>
    self.ring_mol = [_get_macrocycle_ring_mol(mol, strip=False) for mol in tqdm(self.mols)]
  File "MC_Neo.py", line 67, in _get_macrocycle_ring_mol
    atoms_ring = max(ri.AtomRings(), key=len)
ValueError: max() arg is an empty sequence
```
This means there is at least one compounds that has no ring at all. Please check the data.

## Contact
If you have any question, please 📧 Email [Qiushi Feng](mailto:qiushi.feng@unito.it)

## Acknowlegment 
Qiushi Feng would like to thank [Saw Simeon](https://www.linkedin.com/in/sawsimeon/) for his contribution in this project. 
