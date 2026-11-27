from setuptools import setup, find_packages

setup(
    name="MacrocycleWizard",
    version="0.1.0",
    packages=find_packages(),
    install_requires=[
        "numpy>=1.20.0",
        "pandas>=1.3.5",
        "rdkit>=2022.9.5",
        "tqdm>=4.66.1",
        "networkx>=2.6.3",
        "MolVS>=0.1.1",
        "PyBioMed>=1.0",
        "Pillow>=9.4.0",
        "matplotlib>=3.5.3",
        "scikit-learn>=1.0.2",
        "scipy>=1.7.3",
        "biopython>=1.81",
        "mordred>=1.2.0",
        "joblib>=1.3.2",
        #"torch>=1.13.0",
        #"torchvision>=0.14.0",
        #"torchaudio>=0.13.0",
        #"torch-geometric>=2.3.1",
        #"torch-scatter>=2.1.1"
    ],
    author="Qiushi Feng",
    author_email="qiushi.feng@unito.it",
    description="A comprehensive toolkit for macrocycle analysis",
    long_description=open("README.md", encoding="utf-8").read(),
    long_description_content_type="text/markdown",
    url="https://github.com/MedChemBeyond/MacrocycleWizard",
    classifiers=[
        "Programming Language :: Python :: 3",
        "License :: OSI Approved :: MIT License",
        "Operating System :: OS Independent",
        "Topic :: Scientific/Engineering :: Chemistry",
        "Topic :: Scientific/Engineering :: Bio-Informatics"
    ],
    python_requires=">=3.7", 
)