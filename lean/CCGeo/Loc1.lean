import CCGeo.Fixed

namespace CCGeo.Fixed
set_option maxHeartbeats 0
set_option maxRecDepth 40000

theorem t1 : total 1 false = 3 * scale := by
  decide +kernel

theorem g1 : total 1 true = 4 * scale := by
  decide +kernel

theorem t5 : total 5 false = 223 * scale := by
  decide +kernel

theorem g5 : total 5 true = 284 * scale := by
  decide +kernel

theorem t9 : total 9 false = 5353 * scale := by
  decide +kernel

theorem g9 : total 9 true = 5496 * scale := by
  decide +kernel

theorem t13 : total 13 false = 82621 * scale := by
  decide +kernel

theorem g13 : total 13 true = 87936 * scale := by
  decide +kernel

end CCGeo.Fixed
