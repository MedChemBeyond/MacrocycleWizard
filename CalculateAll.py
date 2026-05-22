# CalculateAll.py

"""
Calculate all Molecular Descriptors (MolDs) for molecules
Author: MacrocycleWizard
"""

import pandas as pd
from MacrocycleWizard.MolD.calculator import MolCalculator
import sys

def calculate_molds(input_file="Test_small.csv", output_file="test_result_small.csv", smiles_col="SMILES"):
    """
    Calculate all molecular descriptors for molecules in input CSV
    
    Parameters:
    -----------
    input_file : str
        Input CSV file path (default: "Test.csv")
    output_file : str
        Output CSV file path (default: "test_result.csv")
    smiles_col : str
        Name of SMILES column (default: "SMILES")
    """

    df_input = pd.read_csv(input_file)
    smiles_list = df_input[smiles_col].tolist()
    
    # Calculate all descriptors
    calculator = MolCalculator(smiles_list)
    result_df = calculator.calculate_all()
    output_df = pd.concat([df_input, result_df], axis=1)
    output_df.to_csv(output_file, index=False)
    print(f"  ✓ Saved to: {output_file}")
    
    # Summary
    print("\n" + "="*60)
    print("Summary:")
    print(f"  Molecules:         {len(output_df)}")
    print(f"  Original columns:  {len(df_input.columns)}")
    print(f"  New descriptors:   {len(result_df.columns)}")
    print(f"  Total columns:     {len(output_df.columns)}")
    print("="*60)
    print("Done! ✓\n")
    
    return output_df

def main():
    """Main entry point with command line arguments support"""
    
    # Default values
    input_file = "Test_small.csv"
    output_file = "test_result_small.csv"
    smiles_col = "SMILES"
    
    # Parse simple command line arguments
    if len(sys.argv) > 1:
        input_file = sys.argv[1]
    if len(sys.argv) > 2:
        output_file = sys.argv[2]
    if len(sys.argv) > 3:
        smiles_col = sys.argv[3]
    
    try:
        calculate_molds(input_file, output_file, smiles_col)
    except FileNotFoundError:
        print(f"\n✗ Error: File '{input_file}' not found!")
        sys.exit(1)
    except KeyError as e:
        print(f"\n✗ Error: Column {e} not found in input file!")
        print(f"  Available columns: {pd.read_csv(input_file).columns.tolist()}")
        sys.exit(1)
    except Exception as e:
        print(f"\n✗ Error: {str(e)}")
        sys.exit(1)

if __name__ == "__main__":
    main()