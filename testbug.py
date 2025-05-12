# test_debug.py
import sys
print("Python路径:", sys.path)

try:
    import MacrocycleWizard
    print("MacrocycleWizard包路径:", MacrocycleWizard.__file__)
except ImportError as e:
    print("导入MacrocycleWizard失败:", e)

try:
    from MacrocycleWizard.MolCalculator import MolCalculator
    print("成功导入MolCalculator类")
except ImportError as e:
    print("导入MolCalculator失败:", e)