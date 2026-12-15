import CCGeo.Fixed

namespace CCGeo.Fixed
set_option maxHeartbeats 0
set_option maxRecDepth 40000

theorem t0 : total 0 false = 1 * scale := by
  decide +kernel

theorem t4 : total 4 false = 81 * scale := by
  decide +kernel

theorem g4 : total 4 true = 108 * scale := by
  decide +kernel

theorem t8 : total 8 false = 2605 * scale := by
  decide +kernel

theorem g8 : total 8 true = 2748 * scale := by
  decide +kernel

theorem t12 : total 12 false = 42619 * scale := by
  decide +kernel

theorem g12 : total 12 true = 43968 * scale := by
  decide +kernel

theorem t16 : total 16 false = 221033 * scale := by
  decide +kernel

theorem g16 : total 16 true = 403008 * scale := by
  decide +kernel

end CCGeo.Fixed
