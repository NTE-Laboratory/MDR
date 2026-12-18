#!/usr/bin/env python3
import os
import shutil
from pathlib import Path

# Directory to search
root_dir = Path("Histology_ex").expanduser()

if not root_dir.exists():
    print(f"Error: {root_dir} does not exist")
    exit(1)

# Find all folders that contain a "Microglia" subfolder
folders_to_rename = []

for item in root_dir.rglob("*"):
    if item.is_dir() and item.name == "Microglia":
        parent = item.parent
        if not parent.name.endswith(".tif.frames"):
            folders_to_rename.append(parent)

if not folders_to_rename:
    print("No folders found containing a 'Microglia' subfolder")
    exit(0)

# Remove duplicates (in case of nested structures)
folders_to_rename = list(set(folders_to_rename))
folders_to_rename.sort()

print(f"Found {len(folders_to_rename)} folder(s) to rename:\n")
for folder in folders_to_rename:
    new_name = folder.parent / f"{folder.name}.tif.frames"
    print(f"  {folder.name}")
    print(f"    → {new_name.name}\n")

# Ask for confirmation
response = input("Proceed with renaming? (yes/no): ").strip().lower()

if response == "yes":
    for folder in folders_to_rename:
        new_name = folder.parent / f"{folder.name}.tif.frames"
        try:
            shutil.move(str(folder), str(new_name))
            print(f"✓ Renamed: {folder.name} → {new_name.name}")
        except Exception as e:
            print(f"✗ Error renaming {folder.name}: {e}")
    print("\nDone!")
else:
    print("Cancelled.")
