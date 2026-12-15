import CCGeo.Loc0
import CCGeo.Loc1
import CCGeo.Loc2
import CCGeo.Loc3

namespace CCGeo.Fixed
set_option maxHeartbeats 0
set_option maxRecDepth 40000

theorem degree48 :
    2 * total 16 false = 442066 * scale := by
  rw [t16]
  decide +kernel

theorem ccsd48 :
    scale +
    total 1 true +
    total 2 true +
    total 3 true +
    total 4 true +
    total 5 true +
    total 6 true +
    total 7 true +
    total 8 true +
    total 9 true +
    total 10 true +
    total 11 true +
    total 12 true +
    total 13 true +
    total 14 true +
    total 15 true +
    total 16 true +
    36 * (2 * total 16 false) = 16966113 * scale := by
  rw [g1, g2, g3, g4, g5, g6, g7, g8, g9, g10, g11, g12, g13, g14, g15, g16, t16]
  decide +kernel

theorem other48 :
    total 0 false +
    total 1 false +
    total 2 false +
    total 3 false +
    total 4 false +
    total 5 false +
    total 6 false +
    total 7 false +
    total 8 false +
    total 9 false +
    total 10 false +
    total 11 false +
    total 12 false +
    total 13 false +
    total 14 false +
    total 15 false +
    38 * total 16 false = 8897162 * scale := by
  rw [t0, t1, t2, t3, t4, t5, t6, t7, t8, t9, t10, t11, t12, t13, t14, t15, t16]
  decide +kernel

end CCGeo.Fixed
