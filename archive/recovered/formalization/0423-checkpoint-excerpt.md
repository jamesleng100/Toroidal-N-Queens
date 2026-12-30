# Formalization checkpoint, 04:23 UTC

Lean 4.19.0 and Mathlib pinned. Run 21 passed a fresh warning-free Lake build of all 107 modules plus umbrella and all 37 axiom reports with Lean's standard foundations. The further optional replay in a fresh Mathlib environment met duplicate normalized private names. Run 22 now checks unique names and shared equations for pairMain and maskSign. The branch is lean-check-dec30. The current main release is the earlier starter commit 67a9ebb. All standard runs use ephemeral workflow on test branch only.
