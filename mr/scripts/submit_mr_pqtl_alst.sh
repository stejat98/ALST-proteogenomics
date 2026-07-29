#!/bin/bash
# Deprecated — MR was split into 8 runnable pieces (forward + 7 reverse array tasks).
#
# Use instead:
#   sbatch "$(dirname "$0")/submit_mr_forward_cis.sh"
#   sbatch "$(dirname "$0")/submit_mr_reverse_alst_array.sh"
#
# OPENGWAS_JWT must still be set for both.


# Resolve all input/output paths through the repository configuration.
source "${ALST_REPO:-.}/config/config.sh"

echo "DEPRECATED script: use submit_mr_forward_cis.sh and submit_mr_reverse_alst_array.sh" >&2
exit 1
