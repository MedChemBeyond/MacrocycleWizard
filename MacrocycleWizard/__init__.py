"""MacrocycleWizard/__init__.py"""

__version__ = "0.1.0"

from .MolD.base import MacrocycleCalculator
from .MolD.basic.GroupA import GroupA

class MacrocycleWizard:
    """Main interface class for managing all descriptor calculations"""
    
    def __init__(self, smiles_list):
        """
        Initialize MacrocycleWizard
        
        Parameters:
        -----------
        smiles_list : list
            List of SMILES strings
        """
        self.smiles_list = smiles_list
        self._groupa = None
    
    @property
    def groupa(self):
        """Lazy initialization of GroupA"""
        if self._groupa is None:
            self._groupa = GroupA(self.smiles_list)
        return self._groupa
    
    @property
    def BasicMolD(self):
        """BasicMolD is an alias for groupa"""
        return self.groupa

__all__ = ['MacrocycleWizard', 'MacrocycleCalculator', 'GroupA']