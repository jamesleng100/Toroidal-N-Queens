import Lean
import Lean.Replay

/-!
Replay the safe, total definitions and proofs from every project module
on a fresh Mathlib environment using Lean's kernel. Never add project
axioms to this environment, even for compiler-generated helpers.
The input is the compiled declarations. No tactic script is rerun.
-/
open Lean

def main : IO Unit := do
  initSearchPath (← findSysroot)
  let full ← importModules #[{module := `ToroidalQueens}] {}
  let base ← importModules #[{module := `Mathlib}] {}
  let mut toReplay : Std.HashMap Name ConstantInfo := {}
  let mut modules := 0
  let mut theorems := 0
  let mut excluded := 0
  for mod in full.header.moduleNames, data in full.header.moduleData do
    if (`ToroidalQueens : Name).isPrefixOf mod then
      modules := modules + 1
      for ci in data.constants do
        if ci.getUsedConstantsAsSet.contains `sorryAx then
          throw <| IO.userError s!"Placeholder in {ci.name}"
        if ci matches .axiomInfo _ then
          unless ci.isUnsafe do
            throw <| IO.userError s!"Project axiom {ci.name}"
          excluded := excluded + 1
        else if !base.contains ci.name && !ci.isUnsafe && !ci.isPartial then
          if ci matches .thmInfo _ then
            theorems := theorems + 1
          toReplay := toReplay.insert ci.name ci
  let checked ← Environment.replay toReplay base
  for (name, ci) in toReplay.toList do
    if ci matches .thmInfo _ then
      unless (checked.find? name).any (fun t => t matches .thmInfo _) do
        throw <| IO.userError s!"Theorem not replayed: {name}"
  for decl in [`ToroidalQueens.sharp_asymptotic, `ToroidalQueens.toroidal_n_queens,
      `ToroidalQueens.asymptotic_equivalent, `ToroidalQueens.exponential_asymptotic] do
    unless (checked.find? decl).any (fun ci => ci matches .thmInfo _) do
      throw <| IO.userError s!"Missing theorem {decl}"
  IO.println s!"Kernel replay passed for {toReplay.size} declarations from {modules} modules."
  IO.println s!"Rechecked {theorems} theorem declarations. Excluded {excluded} unsafe axiom entries."
