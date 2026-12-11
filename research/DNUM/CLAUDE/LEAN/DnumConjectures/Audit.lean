import DnumConjectures.Common.StaticSpherical
import DnumConjectures.Common.KappaDEC
import DnumConjectures.Common.Switch
import DnumConjectures.Claude.CL127
import DnumConjectures.Claude.ShellTowers
import DnumConjectures.Claude.OQ70_DecExponent
import DnumConjectures.Claude.OQ89_KappaBracket
import DnumConjectures.Claude.SwitchCombinatorics
import DnumConjectures.Claude.TorusBisection
import DnumConjectures.Principal.PR06_KappaConjecture

/-!
# Axiom audit (trusted-proof register)

Every theorem proved in this package is listed here. `#guard_msgs` makes `lake build` fail if
any of them comes to depend on anything beyond Lean's three standard axioms — in particular
on `sorryAx`. Open targets are `def … : Prop` and are never theorems, so they cannot be used
as premises. A newly proved theorem is added here when it lands.
-/

/-- info: 'Dnum.Claude.CL127.b_zero' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms Dnum.Claude.CL127.b_zero

/-- info: 'Dnum.Claude.CL127.calibration_slope_v' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms Dnum.Claude.CL127.calibration_slope_v

/-- info: 'Dnum.Claude.CL127.calibration_slope_u' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms Dnum.Claude.CL127.calibration_slope_u

/-- info: 'Dnum.Claude.CL127.beta_ge' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms Dnum.Claude.CL127.beta_ge

/-- info: 'Dnum.Claude.CL127.beta_pos' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms Dnum.Claude.CL127.beta_pos

/-- info: 'Dnum.Claude.ShellTowers.lemmaA_sub' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms Dnum.Claude.ShellTowers.lemmaA_sub

/-- info: 'Dnum.Claude.ShellTowers.lemmaA_add' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms Dnum.Claude.ShellTowers.lemmaA_add

/-- info: 'Dnum.Claude.Switch.oq155_of_closed_form' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms Dnum.Claude.Switch.oq155_of_closed_form

/-- info: 'Dnum.Principal.PR06.not_pr06_conjecture' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms Dnum.Principal.PR06.not_pr06_conjecture
