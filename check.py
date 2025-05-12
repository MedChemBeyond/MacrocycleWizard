import sys
print("Python path:")
for p in sys.path:
    print(f"  - {p}")

try:
    import MacrocycleWizard
    print("\nFound MacrocycleWizard package at:")
    print(MacrocycleWizard.__file__)
except ImportError as e:
    print(f"\nCannot import MacrocycleWizard: {e}")