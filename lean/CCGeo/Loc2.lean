import CCGeo.Fixed

namespace CCGeo.Fixed
set_option maxHeartbeats 0
set_option maxRecDepth 40000

theorem t2 : total 2 false = 9 * scale := by
  decide +kernel

theorem g2 : total 2 true = 12 * scale := by
  decide +kernel

theorem t6 : total 6 false = 549 * scale := by
  decide +kernel

theorem g6 : total 6 true = 652 * scale := by
  decide +kernel

theorem t10 : total 10 false = 10819 * scale := by
  decide +kernel

theorem g10 : total 10 true = 10992 * scale := by
  decide +kernel

theorem t14 : total 14 false = 138985 * scale := by
  decide +kernel

theorem g14 : total 14 true = 174896 * scale := by
  decide +kernel

end CCGeo.Fixed
