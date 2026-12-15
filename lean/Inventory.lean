import CCGeo
import Lean

/- Inspect the actual project modules loaded by the root import.
   This command does not contribute any declarations to the library. -/
open Lean in
run_cmd do
  let env ← getEnv
  for mod in env.header.moduleNames, data in env.header.moduleData do
    if (`CCGeo).isPrefixOf mod then
      IO.println s!"module {mod}"
      for decl in data.constants do
        match decl with
        | .thmInfo info =>
          let ranged := (← findDeclarationRanges? info.name).isSome
          let ax ← collectAxioms info.name
          IO.println s!"theorem {mod} {info.name} {ranged} {ax}"
        | .axiomInfo info =>
          unless info.isUnsafe do
            throwError "unexpected project axiom {info.name}"
        | _ => pure ()
