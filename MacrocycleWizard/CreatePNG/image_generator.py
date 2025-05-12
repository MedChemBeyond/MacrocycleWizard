"""
CreatePNG module: Convert molecule SMILES to PNG images
Allows users to generate visual representations of molecular structures
"""

import os
from rdkit import Chem
from rdkit.Chem import Draw, rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D
from tqdm import tqdm
from molvs import standardize_smiles
import pandas as pd
from PIL import Image

# Enable CoordGen as the preferred 2D coordinate generator
rdDepictor.SetPreferCoordGen(True)

def standardise(smiles):
    """
    Standardize SMILES string
    
    Parameters:
        smiles: Input SMILES string
        
    Returns:
        Standardized SMILES string
    """
    return standardize_smiles(smiles)

def create_directory(path):
    """
    Safely create directory if it doesn't exist
    
    Parameters:
        path: Directory path
        
    Returns:
        True if successful, False otherwise
    """
    try:
        if not os.path.exists(path):
            os.makedirs(path)
        return True
    except OSError as e:
        print(f"Error creating directory {path}: {e}")
        return False

def process_molecules(sample_data, output_dir=None):
    """
    Process molecules and create image files
    
    Parameters:
        sample_data: pandas DataFrame containing molecule information, must have 'SMILES' column
        output_dir: Output directory path, if None uses "Overall_images" in current directory
        
    Returns:
        None
    """
    # If no output directory provided, use default
    if output_dir is None:
        output_dir = os.path.join(os.getcwd(), "Overall_images")
    
    # Ensure data has standardized SMILES
    if 'Standardise_SMILES' not in sample_data.columns:
        sample_data['Standardise_SMILES'] = sample_data['SMILES'].apply(standardise)
    
    # Drop duplicates
    sample_data = sample_data.drop_duplicates(subset='Standardise_SMILES', keep="first")
    
    # Create directory
    if not create_directory(output_dir):
        print("Failed to create output directory. Exiting.")
        return

    # Process molecules
    for index, row in tqdm(sample_data.iterrows(), total=len(sample_data)):
        molecule = row['Standardise_SMILES']
        mol_id = row['ID'] if 'ID' in row else f"Molecule_{index}"
        
        if not molecule:
            print(f"Empty SMILES string at index {index}")
            continue

        try:
            mol = Chem.MolFromSmiles(molecule)
            if mol is None:
                print(f"Failed to parse SMILES at index {index}: {molecule}")
                continue

            # Create and save PNG
            try:
                drawer = rdMolDraw2D.MolDraw2DCairo(600, 600)
                drawer.drawOptions().clearBackground = False
                drawer.drawOptions().addStereoAnnotation = False
                drawer.drawOptions().legendFontSize = 24

                # Add Molecular Names 
                drawer.DrawMolecule(mol, legend=str(mol_id))  
                drawer.FinishDrawing()
                img_data = drawer.GetDrawingText()
                png_path = os.path.join(output_dir, f"{mol_id}.png")
                with open(png_path, 'wb') as f:
                    f.write(img_data)
            except Exception as e:
                print(f"Error creating PNG for molecule {mol_id}: {e}")

        except Exception as e:
            print(f"Error processing molecule at index {index}: {e}")

    print(f"Processing completed. Images saved to: {output_dir}")