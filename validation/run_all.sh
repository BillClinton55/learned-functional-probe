#!/usr/bin/env bash
# Run the validation suite the way results/validation/ was made, from the repository root:
#   bash validation/run_all.sh
# Set OMP_NUM_THREADS to the number of threads to use. Expect a few hours on a laptop: the suite makes more than 200
# Kohn-Sham calculations.
set -u
run() { python -m "validation.$1" "$2"; }

for script in v1_energy v2_first_derivative v3_exact_reference v6_smoothness v7_density_only; do
  run "$script" gdb_14                                            # ethanol
done
for molecule in gdb_14 gdb_11 gdb_13 gdb_15; do                   # ethanol, acetaldehyde, propane, dimethyl ether
  run v4_second_derivative "$molecule"
done
for molecule in gdb_14 gdb_12 gdb_15; do                          # ethanol, formamide, dimethyl ether
  run v8_field_response "$molecule"
done
for molecule in gdb_11 gdb_12 gdb_13 gdb_14 gdb_15 gdb_16 gdb_17; do   # every molecule of the first set with three heavy atoms
  run v5_third_derivative "$molecule"
done
python -m validation.third_table
python -m validation.summarise
