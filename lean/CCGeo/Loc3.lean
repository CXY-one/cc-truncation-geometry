import CCGeo.Fixed

namespace CCGeo.Fixed
set_option maxHeartbeats 0
set_option maxRecDepth 40000

theorem t3 : total 3 false = 27 * scale := by
  decide +kernel

theorem g3 : total 3 true = 36 * scale := by
  decide +kernel

theorem t7 : total 7 false = 1231 * scale := by
  decide +kernel

theorem g7 : total 7 true = 1364 * scale := by
  decide +kernel

theorem t11 : total 11 false = 21601 * scale := by
  decide +kernel

theorem g11 : total 11 true = 21984 * scale := by
  decide +kernel

theorem t15 : total 15 false = 191181 * scale := by
  decide +kernel

theorem g15 : total 15 true = 298248 * scale := by
  decide +kernel

end CCGeo.Fixed
