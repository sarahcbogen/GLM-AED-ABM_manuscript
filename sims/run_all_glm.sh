#!/bin/bash

# Run GLM for sim_main, sim_noParts, and sim_doubleKePhy

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
glm_exe="/workspaces/phyto_workspace/AED_Tools/GLM/glm"

if [ ! -x "$glm_exe" ]; then
  echo "ERROR: GLM executable not found or not executable: $glm_exe"
  exit 1
fi

sims=("sim_main" "sim_noParts" "sim_doubleKePhy")

for sim in "${sims[@]}"; do
  sim_path="$script_dir/$sim"
  
  if [ ! -d "$sim_path" ]; then
    echo "WARNING: Directory not found, skipping: $sim_path"
    continue
  fi
  
  echo ""
  echo "============================================================"
  echo "Running GLM in: $sim"
  echo "============================================================"
  
  cd "$sim_path" || {
    echo "ERROR: Could not change to directory: $sim_path"
    exit 1
  }
  
  "$glm_exe"
  
  if [ $? -eq 0 ]; then
    echo "✓ $sim completed successfully"
  else
    echo "✗ $sim failed with exit code $?"
  fi
done

echo ""
echo "============================================================"
echo "All simulations processed"
echo "============================================================"
