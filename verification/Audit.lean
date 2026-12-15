import Lean
import SeuratSharding

open Lean

-- Use imported module declarations, including private and generated constants.
run_cmd do
  let header := (← getEnv).header
  let allowed := [`propext, `Quot.sound, `Classical.choice]
  let mut total := 0
  for mod in header.moduleNames, data in header.moduleData do
    if (`SeuratSharding).isPrefixOf mod then
      for name in data.constNames do
        for ax in ← collectAxioms name do
          unless allowed.contains ax do
            throwError "{name} depends on unexpected axiom {ax}"
        total := total + 1
      logInfo m!"{mod}: {data.constNames.size} constants"
  if total == 0 then throwError "No project declarations found"
  logInfo m!"Audited {total} constants."
