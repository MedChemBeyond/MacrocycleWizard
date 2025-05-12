"""
Test script for MacrocycleWizard package
"""
import os
import pandas as pd
import numpy as np
from rdkit import Chem

# 尝试直接导入类
from MacrocycleWizard.MolCalculator.calculator import MolCalculator
from MacrocycleWizard.Scaffold.scaffold import ScaffoldAnalyzer
from MacrocycleWizard.CreatePNG.image_generator import process_molecules

def create_test_data():
    """Create test data with some example macrocyclic molecules"""
    smiles_list = [
        'CC[C@H](C)[C@@H]1NC(=O)[C@H](Cc2ccc(OC)cc2)NC(=O)CCCSC[C@H](NC(=O)[C@H](CC(N)=O)NC(=O)[C@H](CCC(N)=O)NC1=O)C(=O)N1CCC[C@H]1C(=O)N[C@@H](CC(C)C)C(=O)NCC(N)=O',
        'CCN(CC)CCS(=O)(=O)[C@@H]1CCN2[C@H]1C(=O)O[C@H](C(C)C)[C@H](C)\C=C\C(=O)NC\C=C\C(\C)=C\[C@@H](O)CC(=O)Cc1nc(co1)C2=O',
        'COc1cc2c(CCN[C@]22CS[C@H]3[C@H]4[C@@H]5N(C)[C@@H](Cc6cc(C)c(OC)c(O)c56)[C@H](O)N4[C@@H](COC2=O)c2c4OCOc4c(C)c(OC(C)=O)c32)cc1O',
        'CSCCC1NC(=O)C(CC(C)C)NC(=O)C(CCCNC(N)=N)NC(=O)C(CO)NC(=O)C2CSSCC3NC(=O)C(CO)NC(=O)CNC(=O)C(NC(=O)C(CSSCC(N)C(=O)NC(CCCCN)C(=O)NCC(=O)NC(CCCCN)C(=O)NCC(=O)NC(C)C(=O)NC(CCCCN)C(=O)N2)NC(=O)C(CSSCC(NC(=O)C(CCCCN)NC(=O)CNC(=O)C(CO)NC(=O)C(CCCNC(N)=N)NC3=O)C(N)=O)NC(=O)C(CC(O)=O)NC(=O)C(Cc2ccc(O)cc2)NC1=O)C(C)O',
    ]
    
    # Create DataFrame
    test_data = pd.DataFrame({
        'ID': [f'Compound_{i}' for i in range(1, len(smiles_list) + 1)],
        'SMILES': smiles_list
    })
    
    return test_data, smiles_list

def test_mol_calculator(smiles_list):
    """Test MolCalculator functionality"""
    print("\n--- Testing MolCalculator ---")
    
    # Initialize calculator
    calculator = MolCalculator(smiles_list)
    
    # Calculate descriptors
    print("Calculating all descriptors...")
    results = calculator.calculate_all()
    
    # Save results
    results.to_csv("test_descriptors.csv", index=False)
    print(f"Saved {len(results)} molecule descriptors to test_descriptors.csv")
    
    # Print some basic stats
    print("\nBasic statistics:")
    for col in results.columns[:5]:  # Just show first 5 columns for brevity
        if np.issubdtype(results[col].dtype, np.number):
            print(f"{col}: mean={results[col].mean():.2f}, min={results[col].min():.2f}, max={results[col].max():.2f}")
    
    return results

def test_scaffold_analyzer(smiles_list):
    """Test ScaffoldAnalyzer functionality"""
    print("\n--- Testing ScaffoldAnalyzer ---")
    
    # Initialize scaffold analyzer
    scaffold_analyzer = ScaffoldAnalyzer(smiles_list)
    
    # Get all scaffolds
    scaffolds = scaffold_analyzer.get_all_scaffolds()
    
    # Save results
    scaffolds.to_csv("test_scaffolds.csv", index=False)
    print(f"Saved scaffold analysis for {len(scaffolds)} molecules to test_scaffolds.csv")
    
    # Print sample scaffold info
    print("\nSample scaffold data for first molecule:")
    first_mol = scaffolds.iloc[0]
    for col in scaffolds.columns:
        print(f"{col}: {first_mol[col]}")
    
    return scaffolds

def test_image_generator(test_data):
    """Test CreatePNG functionality"""
    print("\n--- Testing CreatePNG ---")
    
    # Create test directory
    output_dir = "test_images"
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)
    
    # Generate images
    print(f"Generating PNG images for {len(test_data)} molecules...")
    process_molecules(test_data, output_dir=output_dir)
    
    # Verify images were created
    created_images = [f for f in os.listdir(output_dir) if f.endswith('.png')]
    print(f"Created {len(created_images)} PNG images in {output_dir}/")
    print("Created images:", created_images)

def main():
    """Run all tests"""
    print("=== MacrocycleWizard Package Test ===\n")
    
    # Create test data
    print("Creating test data...")
    test_data, smiles_list = create_test_data()
    print(f"Created test data with {len(smiles_list)} molecules")
    
    # Run tests
    test_mol_calculator(smiles_list)
    test_scaffold_analyzer(smiles_list)
    test_image_generator(test_data)
    
    print("\n=== All tests completed successfully! ===")

if __name__ == "__main__":
    main()