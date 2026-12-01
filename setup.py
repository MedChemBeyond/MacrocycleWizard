from pathlib import Path
from setuptools import setup, find_packages

RAW_BASE_URL = "https://raw.githubusercontent.com/MedChemBeyond/MacrocycleWizard/master/"
README = (
    (Path(__file__).parent / "README.md")
    .read_text(encoding="utf-8")
    .replace('src="readme_img/', f'src="{RAW_BASE_URL}readme_img/')
    .replace("(readme_img/", f"({RAW_BASE_URL}readme_img/")
)

setup(
    name="MacrocycleWizard",
    version="0.1.2",
    packages=find_packages(include=["MacrocycleWizard", "MacrocycleWizard.*"]),
    install_requires=[
        "numpy>=1.20.0",
        "pandas>=1.3.5",
        "rdkit>=2022.9.5",
        "scipy>=1.7.3",
        "networkx>=2.6.3",
        "MolVS>=0.1.1",
        "PyBioMed>=1.0",
        "Pillow>=9.4.0",
        "tqdm>=4.66.1",
    ],
    author="Qiushi Feng",
    author_email="qiushi.feng@unito.it",
    description="A comprehensive toolkit for macrocycle analysis",
    long_description=README,
    long_description_content_type="text/markdown",
    license="MIT",
    url="https://github.com/MedChemBeyond/MacrocycleWizard",
    project_urls={
        "Source": "https://github.com/MedChemBeyond/MacrocycleWizard",
        "Bug Tracker": "https://github.com/MedChemBeyond/MacrocycleWizard/issues",
        "Web Server": "https://mcwizard.streamlit.app",
    },
    keywords=[
        "macrocycle",
        "cheminformatics",
        "medicinal chemistry",
        "molecular descriptors",
        "rdkit",
    ],
    classifiers=[
        "Programming Language :: Python :: 3",
        "Operating System :: OS Independent",
        "Topic :: Scientific/Engineering :: Chemistry",
        "Topic :: Scientific/Engineering :: Bio-Informatics",
    ],
    python_requires=">=3.7",
)
