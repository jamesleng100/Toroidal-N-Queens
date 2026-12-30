import Lean
import Lean.Replay

/-!
Replay every project module on a fresh Mathlib environment using Lean's
kernel. The input is the compiled declarations. No tactic script is rerun.
This is an additional check after the usual build and axiom audit.
-/
open Lean

def main : IO Unit := do
  initSearchPath (← findSysroot)
  let full ← importModules #[{module := `ToroidalQueens}] {}
  let base ← importModules #[{module := `Mathlib}] {}
  let mut toReplay : Std.HashMap Name ConstantInfo := {}
  let mut modules := 0
  let mut theorems := 0
  for mod in full.header.moduleNames, data in full.header.moduleData do
    if (`ToroidalQueens : Name).isPrefixOf mod then
      modules := modules + 1
      for ci in data.constants do
        if ci matches .axiomInfo _ then
          throw <| IO.userError s!"Project axiom {ci.name}"
        if ci.getUsedConstantsAsSet.contains `sorryAx then
          throw <| IO.userError s!"Placeholder in {ci.name}"
        if ci matches .thmInfo _ then
          theorems := theorems + 1
        if !base.contains ci.name && !ci.isUnsafe && !ci.isPartial then
          toReplay := toReplay.insert ci.name ci
  let checked ← Environment.replay toReplay base
  for decl in [`ToroidalQueens.sharp_asymptotic, `ToroidalQueens.toroidal_n_queens,
      `ToroidalQueens.asymptotic_equivalent] do
    unless (checked.find? decl).any (fun ci => ci matches .thmInfo _) do
      throw <| IO.userError s!"Missing theorem {decl}"
  IO.println s!"Kernel replay passed for {toReplay.size} declarations from {modules} modules."
  IO.println s!"Read {theorems} theorem declarations."
