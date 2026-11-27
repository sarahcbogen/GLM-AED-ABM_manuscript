#!/bin/bash

# Run GLM for the sim_main_hourly simulation directory

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
glm_exe="/workspaces/phyto_workspace/AED_Tools/GLM/glm"
sim="sim_main_hourly"
sim_path="$script_dir/$sim"

if [ ! -x "$glm_exe" ]; then
echo "ERROR: GLM executable not found or not executable: $glm_exe"
exit 1
fi

if [ ! -d "$sim_path" ]; then
echo "ERROR: Directory not found: $sim_path"
exit 1
fi

echo ""
echo "============================================================"
echo "Running GLM in: $sim"
echo "Started at: $(date)"
echo "============================================================"

cd "$sim_path" || {
  echo "ERROR: Could not change to directory: $sim_path"
  exit 1
}

"$glm_exe"
exit_code=$?
  
  echo ""
echo "============================================================"
if [ $exit_code -eq 0 ]; then
echo "✓ $sim completed successfully at $(date)"
else
  echo "✗ $sim failed with exit code $exit_code at $(date)"
exit $exit_code
fi
echo "============================================================"