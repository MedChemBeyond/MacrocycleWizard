# CalculateAll.py

"""
Calculate all Molecular Descriptors (MolDs) for molecules
Author: MacrocycleWizard
"""

import pandas as pd
from MacrocycleWizard.MolD.calculator import MolCalculator
from MacrocycleWizard.Onion.Onion import OnionAnalyzer
import sys
import traceback


def _format_calculation_error(error):
    descriptor = None
    for frame in reversed(traceback.extract_tb(error.__traceback__)):
        if frame.name.startswith("get_"):
            descriptor = frame.name[4:]
            break

    reason = f"{type(error).__name__}: {error}"
    if descriptor:
        return f"{descriptor}: {reason}"
    return reason


def _get_row_id(row, row_index, id_col):
    if id_col in row.index and pd.notna(row[id_col]):
        return row[id_col]
    return row_index + 1


def _clean_smiles(smiles):
    if pd.isna(smiles) or str(smiles).strip() == "":
        raise ValueError("Missing SMILES")
    return str(smiles)


def _calculate_molecule_batch(smiles_values):
    smiles_list = [_clean_smiles(smiles) for smiles in smiles_values]
    descriptor_df = MolCalculator(smiles_list).calculate_all()
    onion_df = OnionAnalyzer(smiles_list).get_all_onion_layers()
    if "SMILES" in onion_df.columns:
        onion_df = onion_df.drop(columns=["SMILES"])
    return pd.concat(
        [
            descriptor_df.reset_index(drop=True),
            onion_df.reset_index(drop=True),
        ],
        axis=1,
    )


def _calculate_rows(row_items, smiles_col, id_col):
    try:
        result_df = _calculate_molecule_batch(
            [row[smiles_col] for _, row in row_items]
        )
        return {
            row_index: result_df.iloc[position].to_dict()
            for position, (row_index, _) in enumerate(row_items)
        }, []
    except Exception as error:
        if len(row_items) == 1:
            row_index, row = row_items[0]
            return {
                row_index: {}
            }, [{
                "ID": _get_row_id(row, row_index, id_col),
                "Reason": _format_calculation_error(error),
            }]

        middle = len(row_items) // 2
        left_results, left_errors = _calculate_rows(
            row_items[:middle], smiles_col, id_col
        )
        right_results, right_errors = _calculate_rows(
            row_items[middle:], smiles_col, id_col
        )
        left_results.update(right_results)
        return left_results, left_errors + right_errors


def _calculate_molds_with_errors(input_file="Test_small.csv", output_file="test_result_small.csv", smiles_col="SMILES", id_col="ID"):
    df_input = pd.read_csv(input_file, encoding="utf_8_sig")
    if smiles_col not in df_input.columns:
        raise KeyError(smiles_col)
    
    if df_input.empty:
        result_rows = []
        errors = []
    else:
        result_by_index, errors = _calculate_rows(
            list(df_input.iterrows()), smiles_col, id_col
        )
        result_rows = [
            result_by_index.get(row_index, {})
            for row_index in df_input.index
        ]

    descriptor_columns = next(
        (list(result_row.keys()) for result_row in result_rows if result_row),
        None
    )
    if descriptor_columns is not None:
        result_rows = [{
            column: result_row.get(column, pd.NA)
            for column in descriptor_columns
        } for result_row in result_rows]

    result_df = pd.DataFrame(result_rows, index=df_input.index)
    if descriptor_columns is not None:
        result_df = result_df.reindex(columns=descriptor_columns)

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
    print(f"  Failed molecules:  {len(errors)}")
    print("="*60)

    if errors:
        print("\nErrors:")
        for error in errors:
            print(f"  ID {error['ID']}: {error['Reason']}")
    else:
        print("\nErrors: none")

    if len(output_df) > 0 and len(errors) == len(output_df):
        print("\n✗ Failed: all molecules failed to calculate.\n")
    elif errors:
        print("\nDone with errors! ⚠\n")
    else:
        print("Done! ✓\n")
    
    return output_df, errors


def calculate_molds(input_file="Test_small.csv", output_file="test_result_small.csv", smiles_col="SMILES", id_col="ID"):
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
    id_col : str
        Name of molecule ID column (default: "ID")
    """
    output_df, _ = _calculate_molds_with_errors(input_file, output_file, smiles_col, id_col)
    return output_df

def main():
    """Main entry point with command line arguments support"""
    
    # Default values
    input_file = "Test_small.csv"
    output_file = "test_result_small.csv"
    smiles_col = "SMILES"
    id_col = "ID"
    
    # Parse simple command line arguments
    if len(sys.argv) > 1:
        input_file = sys.argv[1]
    if len(sys.argv) > 2:
        output_file = sys.argv[2]
    if len(sys.argv) > 3:
        smiles_col = sys.argv[3]
    if len(sys.argv) > 4:
        id_col = sys.argv[4]
    
    try:
        output_df, errors = _calculate_molds_with_errors(input_file, output_file, smiles_col, id_col)
        if len(output_df) > 0 and len(errors) == len(output_df):
            sys.exit(1)
    except FileNotFoundError:
        print(f"\n✗ Error: File '{input_file}' not found!")
        sys.exit(1)
    except KeyError as e:
        print(f"\n✗ Error: Column {e} not found in input file!")
        print(f"  Available columns: {pd.read_csv(input_file, encoding='utf_8_sig').columns.tolist()}")
        sys.exit(1)
    except Exception as e:
        print(f"\n✗ Error: {str(e)}")
        sys.exit(1)

if __name__ == "__main__":
    main()
