"""MacrocycleWizard/MolD/__init__.py"""


from . import base
from . import basic
from . import general
from . import specific

# 导入具体的类
from .basic.GroupA import GroupA

# 创建别名 (Create aliases)
BasicMolD = GroupA  # BasicMolD 是 GroupA 的别名

__all__ = ['base', 'basic', 'general', 'specific', 'GroupA', 'BasicMolD']

