from setuptools import setup, find_packages

setup(
    name="MacrocycleWizard",
    version="0.1.0",
    packages=find_packages(),
    install_requires=[
        "numpy",
        "pandas",
        "rdkit",
        "tqdm",
        "networkx",
        "molvs",
        "PyBioMed",
        "pillow"
    ],
    author="Qiushi Feng",
    author_email="qiushi.feng@unito.it",
    description="A comprehensive toolkit for macrocycle analysis",
    long_description=open("README.md").read(),
    long_description_content_type="text/markdown",
    url="https://github.com/MedChemBeyond/MacrocycleWizard",
    classifiers=[
        "Programming Language :: Python :: 3",
        "License :: OSI Approved :: MIT License",
        "Operating System :: OS Independent",
        "Topic :: Scientific/Engineering :: Chemistry",
        "Topic :: Scientific/Engineering :: Bio-Informatics"
    ],
    python_requires=">=3.6",
)