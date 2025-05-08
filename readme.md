# Macrocycle 2D Molecular Descriptors (MolD) Python Script
Author: Qiushi Feng (冯秋实), from [MedChem beyond lab](https://www.cassmedchem.unito.it) at UniTo, Italy🇮🇹. 

Last Update : **2025-04-30**

### What's New in this Update?
- Move `A00_Heavy_atoms`into MolD group C
- Added Group I MolD, considering the pKa related MolD
- Isolated `B01_ring_smiles` and `B02_peripheral_smiles_list` , the two script MolD to an individual Group **(Group J)**, added three more script MolDs related to the scaffold in Group J.

## Important Notice ⚠️  
Please notice  that this python script is for **internal use only**. It is NOT ❌ ready for publish yet.

## Introdcution 
This **open-source** and **free** python script allow users to calculate MolD for macrocyclic compounds(MC) in different aspect. This will help users to identify and classify different kinds of macrocycle compounds. And it can also help for machine learning model for MC properties. 

In order to describe a MC as comprehensive as possible, we purpose  **135** MolDs, including 130 numeric and 5 script MolD respectively. The **135** MolDs are divided into **8** groups, most of them are inspired from [Viarengo-Baker et al., 2021](https://pubs.rsc.org/en/content/articlelanding/2021/sc/d0sc05788f) and [Cao et al., 2013](https://academic.oup.com/bioinformatics/article/29/8/1092/233093), inlcuding:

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
![image](https://github.com/MedChemBeyond/Code2Use/blob/master/Macrocycle_MolD/List.png)

## Requirements and Packages
For the basic knowledge of [python](https://www.python.org) and [pip](https://pypi.org/project/pip/). Please check their offical guide.

To run the code, you need to install: 
- [rdkit](https://www.rdkit.org) ==2022.9.5
- MolVS == 0.1.1 
- tqdm == 4.66.1
- [PyBioMed](https://github.com/gadsbyfly/PyBioMed)==1.0, which is a python library for various molecular representations of chemicals from [Dong et.al, 2018](https://jcheminf.biomedcentral.com/articles/10.1186/s13321-018-0270-2).
  
If there is any missing package in your enviroment, you can simply install it with:

```
pip install [The package Name]
```

For example:
```
pip install rdkit
```
If you further question, please contact the original developer of the package.

## How to Use the Script

### Step 1: Prepare Your Molecule File

1. Clean up the CSV file with molecule SMILES structures
   - The file must have a column named `SMILES`
   - Save it as CSV format, like `Test.csv`

2. Put this file in the **same folder** as the script

### Step 2: Change the Script (If Needed)

The script reads a file named `Test.csv` by default. If your file has a different name, change this line:

```python
sample_data = pd.read_csv('Test.csv', encoding='utf_8_sig')
```

Change `'Test.csv'` to your orginal csv file name.

### Step 3: Run the Script

#### Using Command Line

1. Open a command window
   - **Windows users**: Open "Start Menu", find and click "Anaconda Prompt"
   - **Mac users**: Open the "Terminal" app

2. Go to the script folder
   ```
   cd folder_path 
   ```
   🔔 `cd` means **change direction** here

3. Run the script in the command line
   ```
   python MC_Neo.py
   ```



### Step 4: View Results

After the script runs, it creates a file named `TestResult.csv` in the same folder.


## How to Change the Script

You can change the script to meet your needs:

### 1. Calculate Only Specific Descriptors

In the `result` method, you can comment out lines for descriptors you don't need. For example, if you don't need `A00_heavy_atom_counts`:

```python
def result(self):
    #A00_heavy_atom_counts = self.get_A00_heavy_atom_count()
    A01_molecular_weights = self.get_A01_molecular_weight()
    ...
```

And also comment the dataframe part:

```python
result_df = pd.DataFrame(
    {
  #"A00_HA": A00_heavy_atom_counts,
  "A01_MW": A01_molecular_weights,
  ...
    })
```

### 2. Change the Output File Name

Change the last line to use a different output file name:

```python
result_df.to_csv("your_file_name.csv", encoding='utf_8_sig')
```

## Expected Result

We evaluate the python script on four MC open-source database [NPMMPD](https://swemacrocycledb.com), [Macrocycle-DB](https://macro-db.dpbio.tech), [CycPeptMPDB](http://cycpeptmpdb.com) and [CyclicPepedia](https://www.biosino.org/iMAC/cyclicpepedia/). We randomly check **20,000 MCs** from these database and our script successfully worked on processing them.

⏰ It takes approxmately  **3.5 hours** minutes on for 20,000 MCs *macOS Sequoia 15.4 on MacBook Air M2 2022*. However, this information is for reference only.

## MolD Explainations

### Group A

- `A01_molecular_weights` to `A06_Num_Rotatable_Bonds`: Lipinski and Veber's molecular descritops.
- `A07_ring_sizes`: The max macrocycle ring size in the MC
- `A08_Kier_index`: Kier's flexibility index, as know as Phi or Φ. See more on [Kier's et al.,1997](https://onlinelibrary.wiley.com/doi/abs/10.1002/qsar.19890080307)
  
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
- `F01` to `F10`: Counts of specific functional groups (carbonyls, carboxylates, alcohols, etc.)
- `F11_PAINS_Count`: Count of Pan Assay Interference Compounds substructures ([PAINS](https://pubs.acs.org/doi/10.1021/jm901137j)).
- `F12_Brenk_Count`: Count of [Brenk filter](https://chemistry-europe.onlinelibrary.wiley.com/doi/10.1002/cmdc.200700139)  matches(undesirable PK/toxicity substructures)
- `F13_NIH_Count`: Count of [NIH filter](https://pubs.rsc.org/en/content/articlelanding/2015/ob/c4ob02287d) matches (reactive/excluded functional groups)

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

### Group H: Topological and Connectivity MolD

💡 **In this group of MolDs, we calculated the MolD by the package [PyBioMed](https://github.com/gadsbyfly/PyBioMed), the details can be found [here](https://www.researchgate.net/publication/235919348_manual_for_chemopy).**


- `H01_Balaban_J_Index`: A topological index sensitive to ring structures and substituent distribution patterns. Particularly useful for macrocycles to optimize substituent arrangement.

- `H02_BertzCT`: Quantifies topological complexity of macrocycles, correlating with synthetic feasibility and conformational diversity. Useful for ranking candidate structures.

- `H03_Petitjean_Index`: Characterizes ring shape through diameter/radius ratio, helping to match macrocycles to target binding pocket geometry.

- `H04_Gutman_Index`: Based on simple vertex degree to characterize topological features, useful for structural classification of macrocycles.

- `H05_Radius` and `H05_Diameter`: Direct quantification of macrocycle size parameters, useful for excluding molecules that don't match target binding pocket dimensions.

- `H06_Graph_Distance_Index`: Focuses on local distance features, reflecting the arrangement patterns of atoms within the macrocycle. Alternative to Wiener index.

- `H07_Xu_Index`: Weights polar atom distribution, balancing membrane permeability and target binding. Essential for transmembrane macrocycles.

- `H08_Harary_Number`: Captures short-range interactions (hydrogen bonds/π-π stacking), essential for designing self-folding macrocycles like cyclic peptides.

- `H09_Chi0`: Reflects basic topological size and complexity of macrocycles. Selected for its ability to characterize overall molecular size, directly impacting pharmacokinetic properties like solubility.

- `H10_Chi4pc`: Measures mixed path/cluster topological features in macrocycles. Chosen to capture complex ring systems with branching, distinguishing between rigid rings and flexible chains relevant for target binding.

- `H11_Chiv3c`: Valence-adjusted connectivity for 3-atom clusters. Incorporates electronic properties of atoms, capturing hydrogen bond donors/acceptors and polarity features crucial for macrocycle binding.

- `H12_DeltaChi0`: Measures deviation between electronic distribution and topological structure. Selected for potential correlation with molecular polarity and charge distribution, predicting macrocycle solubility and membrane permeability.

- `H13_Chi6p`: Characterizes extended continuous atom chains in macrocycles. Higher-order path descriptors reflect ring extensibility and conformational flexibility, influencing binding mode and pocket size matching.

- `H14` to `H23`: Same MolD calculated for the ring structure.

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

### RuntimeWarning: divide by zero in `H11_Chiv3c`

```
>> /Applications/Python/miniconda3/envs/myenv/lib/python3.7/site-packages/PyBioMed-1.0-py3.7.egg/PyBioMed/PyMolecule/connectivity.py:955: RuntimeWarning: divide by zero encountered in double_scalars
>> accum = accum + 1.0 / numpy.sqrt(deltas1.prod())
```

If the denominator is 0 here, the result will return `inf`. You can igonre it first and handle it in the result file if needed.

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
