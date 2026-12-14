import FNE.CCore

/-!
# Mass-uniform core bound

The core shell bound of `CCore` with a constant independent of the mass for 0 ≤ m ≤ 1.
The bounded-energy case pays a factor 1/E², which is integrable near p = 0 in three dimensions.
-/

namespace FNE.PaperIIThm1C

lemma alg_eu (a E w R : ℝ) (hE : E ≠ 0) :
    4 * a / E ^ 3 * (10 * w * E * R) * ((2 * E) ^ 2 * (6 * R) ^ 4) = 207360 * a * (w * R ^ 5) := by
  field_simp; ring

lemma core_small_u {m w ρ ζ E a u v a0 b1 b2 b3 z0 z1 z2 z3 x0 x1 x2 x3 : ℝ}
    (hm : 0 ≤ m) (hm1 : m ≤ 1) (hw : 0 ≤ w) (hρ : 0 ≤ ρ) (hE0 : 0 < E) (ha : 0 ≤ a) (haE : a ≤ E)
    (hsh : 4 * a * (E - a) = m ^ 2 + u ^ 2 + v ^ 2)
    (hz0 : |z0| ≤ ζ) (hz1 : |z1| ≤ ζ) (hz2 : |z2| ≤ ζ) (hz3 : |z3| ≤ ζ)
    (ha0 : |a0| ≤ 3 / 2 * (w * ρ)) (hb1 : |b1| ≤ w * ρ) (hb2 : |b2| ≤ w * ρ) (hb3 : |b3| ≤ w * ρ)
    (hx0 : x0 = E - z0) (hx1 : x1 = a - z1) (hx2 : x2 = u - z2) (hx3 : x3 = v - z3)
    (hER : E ≤ 8 * ((1 + ρ) * (1 + ζ))) :
    4 * a / E ^ 3 * max (-(sform m w a0 b1 b2 b3 x0 x1 x2 x3)) 0
      * ((1 + |E - 2 * a|) ^ 2 * (1 + |u|) ^ 2 * (1 + |v|) ^ 2)
      ≤ w * 2557294092 * ((1 + ρ) * (1 + ζ)) ^ 10 / E ^ 2 := by
  have hζ : 0 ≤ ζ := (abs_nonneg _).trans hz0
  set R := (1 + ρ) * (1 + ζ) with hR
  have hR1 : 1 ≤ R := by nlinarith
  have hρR : ρ ≤ R := by nlinarith
  have hζR : ζ ≤ R := by nlinarith
  have hEE : 4 * a * (E - a) ≤ E ^ 2 := by nlinarith [sq_nonneg (E - 2 * a)]
  have hu : |u| ≤ E := by
    have : u ^ 2 ≤ E ^ 2 := by nlinarith [sq_nonneg v]
    simpa [abs_of_pos hE0] using (sq_le_sq).1 this
  have hv : |v| ≤ E := by
    have : v ^ 2 ≤ E ^ 2 := by nlinarith [sq_nonneg u]
    simpa [abs_of_pos hE0] using (sq_le_sq).1 this
  have hEa : |E - 2 * a| ≤ E := abs_le.2 ⟨by linarith, by linarith⟩
  have y0 : |x0| ≤ 9 * R := by
    have := abs_sub_le_of hx0 hz0; rw [abs_of_pos hE0] at this; linarith
  have y1 : |x1| ≤ 9 * R := by
    have := abs_sub_le_of hx1 hz1; rw [abs_of_nonneg ha] at this; linarith
  have y2 : |x2| ≤ 9 * R := by have := abs_sub_le_of hx2 hz2; linarith
  have y3 : |x3| ≤ 9 * R := by have := abs_sub_le_of hx3 hz3; linarith
  have sqb : ∀ x : ℝ, |x| ≤ 9 * R → x ^ 2 ≤ 81 * R ^ 2 := fun x hx => by
    have := pow_le_pow_left₀ (abs_nonneg x) hx 2
    rw [sq_abs] at this; linarith [this, show (9 * R) ^ 2 = 81 * R ^ 2 by ring]
  have q1 := sqb x1 y1
  have q2 := sqb x2 y2
  have q3 := sqb x3 y3
  have hR2 : 1 ≤ R ^ 2 := one_le_pow₀ hR1
  have hQ : m ^ 2 / 4 + x1 ^ 2 + x2 ^ 2 / 4 + x3 ^ 2 / 4 ≤ (m ^ 2 / 4 + 122) * R ^ 2 := by
    have := mul_le_mul_of_nonneg_left hR2 (by positivity : (0:ℝ) ≤ m ^ 2 / 4)
    linarith
  have hs := abs_sform_le m w a0 b1 b2 b3 x0 x1 x2 x3 ρ hw hρ ha0 hb1 hb2 hb3
  have hsR : |sform m w a0 b1 b2 b3 x0 x1 x2 x3| ≤ w * R ^ 3 * (3 * m ^ 2 + 1200) := by
    have e1 : w * |x0| * (m ^ 2 / 4 + x1 ^ 2 + x2 ^ 2 / 4 + x3 ^ 2 / 4)
        ≤ w * (9 * R) * ((m ^ 2 / 4 + 122) * R ^ 2) :=
      mul_le_mul (mul_le_mul_of_nonneg_left y0 hw) hQ (by positivity) (by positivity)
    have e2 : |x0| * (3 / 2 * (w * ρ)) ≤ 9 * R * (3 / 2 * (w * R)) :=
      mul_le_mul y0 (by nlinarith) (by positivity) (by positivity)
    have e3 : w * ρ * (|x1| + |x2| / 4 + |x3| / 4) ≤ w * R * (9 * R + 9 * R / 4 + 9 * R / 4) :=
      mul_le_mul (mul_le_mul_of_nonneg_left hρR hw) (by linarith) (by positivity) (by positivity)
    have hR3 : R ^ 2 ≤ R ^ 3 := pow_le_pow_right₀ hR1 (by norm_num)
    have h23 : w * R ^ 2 ≤ w * R ^ 3 := mul_le_mul_of_nonneg_left hR3 hw
    have r1 : w * (9 * R) * ((m ^ 2 / 4 + 122) * R ^ 2) = w * R ^ 3 * m ^ 2 * (9 / 4)
        + 1098 * (w * R ^ 3) := by ring
    have r2 : 9 * R * (3 / 2 * (w * R)) = 27 / 2 * (w * R ^ 2) := by ring
    have r3 : w * R * (9 * R + 9 * R / 4 + 9 * R / 4) = 27 / 2 * (w * R ^ 2) := by ring
    have r4 : w * R ^ 3 * (3 * m ^ 2 + 1200) = w * R ^ 3 * m ^ 2 * 3 + 1200 * (w * R ^ 3) := by ring
    have p0 : 0 ≤ w * R ^ 3 * m ^ 2 := by positivity
    have p1 : 0 ≤ w * R ^ 3 := by positivity
    rw [r4]; rw [r1] at e1; rw [r2] at e2; rw [r3] at e3
    linarith
  have hk : 4 * a / E ^ 3 ≤ 4 / E ^ 2 := by
    rw [div_le_div_iff₀ (by positivity) (by positivity)]
    have h3 : a * E ^ 2 ≤ E * E ^ 2 := mul_le_mul_of_nonneg_right haE (sq_nonneg E)
    have h4 : E * E ^ 2 = E ^ 3 := by ring
    linarith
  have hH : (1 + |E - 2 * a|) ^ 2 * (1 + |u|) ^ 2 * (1 + |v|) ^ 2 ≤ (9 * R) ^ 6 := by
    have c1 : 1 + |E - 2 * a| ≤ 9 * R := by linarith
    have c2 : 1 + |u| ≤ 9 * R := by linarith
    have c3 : 1 + |v| ≤ 9 * R := by linarith
    calc _ ≤ (9 * R) ^ 2 * (9 * R) ^ 2 * (9 * R) ^ 2 := by gcongr
      _ = (9 * R) ^ 6 := by ring
  have hm2 : m ^ 2 ≤ 1 := pow_le_one₀ hm hm1
  have hm3 : 3 * m ^ 2 + 1200 ≤ 1203 := by linarith
  have hsm : max (-(sform m w a0 b1 b2 b3 x0 x1 x2 x3)) 0 ≤ w * R ^ 3 * 1203 :=
    (max_le (neg_le_abs _) (abs_nonneg _)).trans
      (hsR.trans (mul_le_mul_of_nonneg_left hm3 (by positivity)))
  have hk0 : 0 ≤ 4 * a / E ^ 3 := by positivity
  have hm0 : 0 ≤ max (-(sform m w a0 b1 b2 b3 x0 x1 x2 x3)) 0 := le_max_right _ _
  have step : 4 * a / E ^ 3 * max (-(sform m w a0 b1 b2 b3 x0 x1 x2 x3)) 0
      * ((1 + |E - 2 * a|) ^ 2 * (1 + |u|) ^ 2 * (1 + |v|) ^ 2)
      ≤ 4 / E ^ 2 * (w * R ^ 3 * 1203) * (9 * R) ^ 6 :=
    mul_le_mul (mul_le_mul hk hsm hm0 (by positivity)) hH (by positivity) (by positivity)
  have e : 4 / E ^ 2 * (w * R ^ 3 * 1203) * (9 * R) ^ 6 = w * 2557294092 * R ^ 9 / E ^ 2 := by
    field_simp; ring
  have hR9 : R ^ 9 ≤ R ^ 10 := pow_le_pow_right₀ hR1 (by norm_num)
  calc _ ≤ _ := step
    _ = _ := e
    _ ≤ w * 2557294092 * R ^ 10 / E ^ 2 := by
      gcongr

set_option maxHeartbeats 800000 in
lemma core_large_u {m w ρ ζ E a u v a0 b1 b2 b3 z0 z1 z2 z3 x0 x1 x2 x3 : ℝ}
    (hm : 0 ≤ m) (hm1 : m ≤ 1) (hw : 0 ≤ w) (hρ : 0 ≤ ρ) (hE0 : 0 < E) (ha : 0 ≤ a) (haE : a ≤ E)
    (hsh : 4 * a * (E - a) = m ^ 2 + u ^ 2 + v ^ 2)
    (hz0 : |z0| ≤ ζ) (hz1 : |z1| ≤ ζ) (hz2 : |z2| ≤ ζ) (hz3 : |z3| ≤ ζ)
    (ha0 : |a0| ≤ 3 / 2 * (w * ρ)) (hb1 : |b1| ≤ w * ρ) (hb2 : |b2| ≤ w * ρ) (hb3 : |b3| ≤ w * ρ)
    (hx0 : x0 = E - z0) (hx1 : x1 = a - z1) (hx2 : x2 = u - z2) (hx3 : x3 = v - z3)
    (hER : 8 * ((1 + ρ) * (1 + ζ)) < E) :
    4 * a / E ^ 3 * max (-(sform m w a0 b1 b2 b3 x0 x1 x2 x3)) 0
      * ((1 + |E - 2 * a|) ^ 2 * (1 + |u|) ^ 2 * (1 + |v|) ^ 2)
      ≤ w * 660960 * ((1 + ρ) * (1 + ζ)) ^ 10 := by
  have hζ : 0 ≤ ζ := (abs_nonneg _).trans hz0
  set R := (1 + ρ) * (1 + ζ) with hR
  have hR1 : 1 ≤ R := by nlinarith
  have hρR : ρ ≤ R := by nlinarith
  have hζR : ζ ≤ R := by nlinarith
  have hRHS : 0 ≤ w * 660960 * R ^ 10 := by positivity
  set s := sform m w a0 b1 b2 b3 x0 x1 x2 x3 with hsdef
  by_cases hs : 0 ≤ s
  · rw [max_eq_right (by linarith : -s ≤ 0), mul_zero, zero_mul]; exact hRHS
  push_neg at hs
  set Q := m ^ 2 / 4 + x1 ^ 2 + x2 ^ 2 / 4 + x3 ^ 2 / 4 with hQdef
  set L := |x1| + |x2| / 4 + |x3| / 4 with hLdef
  have hL0 : 0 ≤ L := by positivity
  have hQ0 : 0 ≤ Q := by positivity
  have hx0lo : 7 * R ≤ x0 := by
    have := le_abs_self z0; rw [hx0]; linarith
  have hx0hi : x0 ≤ 2 * E := by
    have := neg_abs_le z0; rw [hx0]; linarith
  have hx0pos : 0 < x0 := by linarith
  have hbs := bsum_le x1 x2 x3 b1 b2 b3 (w * ρ) hb1 hb2 hb3
  -- negativity forces Q < 3ρ
  have hQρ : Q < 3 * ρ := by
    by_contra hcon
    push_neg at hcon
    have hLQ : L ^ 2 ≤ 3 / 2 * Q := by
      have h1 := wcs3 x1 x2 x3
      rw [← hLdef] at h1
      have h2 : 0 ≤ m ^ 2 / 4 := by positivity
      linarith [hQdef]
    have hsq : (ρ * L) ^ 2 ≤ (x0 * Q / 2) ^ 2 := by
      have i1 : (ρ * L) ^ 2 ≤ ρ ^ 2 * (3 / 2 * Q) := by
        rw [mul_pow]; exact mul_le_mul_of_nonneg_left hLQ (sq_nonneg ρ)
      have i2 : 49 * R ^ 2 ≤ x0 ^ 2 := by
        have h := pow_le_pow_left₀ (by positivity) hx0lo 2
        have e : (7 * R) ^ 2 = 49 * R ^ 2 := by ring
        linarith
      have i3 : ρ ^ 2 ≤ R ^ 2 * ρ := by
        have hRR : R ≤ R ^ 2 := by
          have := mul_le_mul_of_nonneg_left hR1 (by positivity : (0:ℝ) ≤ R)
          rw [mul_one] at this; rw [sq]; exact this
        have h := mul_le_mul_of_nonneg_right (hρR.trans hRR) hρ
        rw [sq ρ]; exact h
      have i4 : ρ ^ 2 * (3 / 2 * Q) ≤ R ^ 2 * ρ * (3 / 2 * Q) :=
        mul_le_mul_of_nonneg_right i3 (by positivity)
      have i5 : R ^ 2 * ρ * (3 / 2 * Q) ≤ R ^ 2 * (Q / 3) * (3 / 2 * Q) :=
        mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (by linarith) (by positivity))
          (by positivity)
      have i6 : R ^ 2 * (Q / 3) * (3 / 2 * Q) ≤ x0 ^ 2 * Q ^ 2 / 4 := by
        have h := mul_le_mul_of_nonneg_right i2 (sq_nonneg Q)
        have e : R ^ 2 * (Q / 3) * (3 / 2 * Q) = (R ^ 2 * Q ^ 2) / 2 := by ring
        have p : 0 ≤ R ^ 2 * Q ^ 2 := by positivity
        rw [e]; linarith
      have i7 : (x0 * Q / 2) ^ 2 = x0 ^ 2 * Q ^ 2 / 4 := by ring
      linarith
    have hle : ρ * L ≤ x0 * Q / 2 :=
      (pow_le_pow_iff_left₀ (by positivity) (by positivity) (by norm_num)).1 hsq
    have hlow : w * x0 * Q - x0 * (3 / 2 * (w * ρ)) - w * ρ * L ≤ s := by
      have t1 : -(x0 * (3 / 2 * (w * ρ))) ≤ x0 * a0 := by
        have h1 := mul_le_mul_of_nonneg_left ha0 hx0pos.le
        have h2 := neg_abs_le (x0 * a0)
        rw [abs_mul, abs_of_pos hx0pos] at h2
        linarith
      have t2 := le_abs_self (x1 * b1 + x2 * b2 / 4 + x3 * b3 / 4)
      rw [← hLdef] at hbs
      rw [hsdef, sform, ← hQdef]; linarith
    have hnn : 0 ≤ w * x0 * Q - x0 * (3 / 2 * (w * ρ)) - w * ρ * L := by
      have e : w * x0 * Q - x0 * (3 / 2 * (w * ρ)) - w * ρ * L
          = w * (x0 * (Q - 3 / 2 * ρ) - ρ * L) := by ring
      rw [e]
      have : x0 * Q / 2 ≤ x0 * (Q - 3 / 2 * ρ) := by
        have := mul_le_mul_of_nonneg_left (by linarith : Q / 2 ≤ Q - 3 / 2 * ρ) hx0pos.le
        linarith
      exact mul_nonneg hw (by linarith)
    linarith
  -- consequences of Q < 3ρ
  have hR2 : R ≤ R ^ 2 := by
    have := mul_le_mul_of_nonneg_left hR1 (by positivity : (0:ℝ) ≤ R)
    rw [mul_one] at this; rw [sq]; exact this
  have hm4 : 0 ≤ m ^ 2 / 4 := by positivity
  have q1 := sq_nonneg x1
  have q2 := sq_nonneg x2
  have q3 := sq_nonneg x3
  have s1 : x1 ^ 2 < 4 * R ^ 2 := by linarith [hQdef]
  have s2 : x2 ^ 2 < 16 * R ^ 2 := by linarith [hQdef]
  have s3 : x3 ^ 2 < 16 * R ^ 2 := by linarith [hQdef]
  have y1 : |x1| < 2 * R :=
    abs_lt_of_sq_lt_sq (by rw [show (2 * R) ^ 2 = 4 * R ^ 2 by ring]; exact s1) (by positivity)
  have y2 : |x2| < 4 * R :=
    abs_lt_of_sq_lt_sq (by rw [show (4 * R) ^ 2 = 16 * R ^ 2 by ring]; exact s2) (by positivity)
  have y3 : |x3| < 4 * R :=
    abs_lt_of_sq_lt_sq (by rw [show (4 * R) ^ 2 = 16 * R ^ 2 by ring]; exact s3) (by positivity)
  have ha3 : a ≤ 3 * R := by
    have e : a = x1 + z1 := by rw [hx1]; ring
    have := le_abs_self x1; have := le_abs_self z1; linarith
  have hu5 : |u| ≤ 5 * R := by
    have e : u = x2 + z2 := by rw [hx2]; ring
    rw [e]; have := abs_add_le x2 z2; linarith
  have hv5 : |v| ≤ 5 * R := by
    have e : v = x3 + z3 := by rw [hx3]; ring
    rw [e]; have := abs_add_le x3 z3; linarith
  have hL4 : L ≤ 4 * R := by linarith
  -- size of the multiplier
  have hsR : |s| ≤ 10 * w * E * R := by
    have hb := abs_sform_le m w a0 b1 b2 b3 x0 x1 x2 x3 ρ hw hρ ha0 hb1 hb2 hb3
    rw [← hsdef, abs_of_pos hx0pos, ← hQdef, ← hLdef] at hb
    have e1 : w * x0 * Q ≤ w * (2 * E) * (3 * R) :=
      mul_le_mul (mul_le_mul_of_nonneg_left hx0hi hw) (by linarith) hQ0 (by positivity)
    have e2 : x0 * (3 / 2 * (w * ρ)) ≤ 2 * E * (3 / 2 * (w * R)) :=
      mul_le_mul hx0hi (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hρR hw) (by norm_num))
        (by positivity) (by positivity)
    have e3 : w * ρ * L ≤ w * R * (4 * R) :=
      mul_le_mul (mul_le_mul_of_nonneg_left hρR hw) hL4 hL0 (by positivity)
    have e4 : w * R * (4 * R) ≤ w * E * R := by
      have h4 : 4 * R ≤ E := by linarith
      have := mul_le_mul_of_nonneg_left h4 (by positivity : (0:ℝ) ≤ w * R)
      have e5 : w * R * E = w * E * R := by ring
      linarith
    have e6 : w * (2 * E) * (3 * R) = 6 * (w * E * R) := by ring
    have e7 : 2 * E * (3 / 2 * (w * R)) = 3 * (w * E * R) := by ring
    have e8 : 10 * w * E * R = 10 * (w * E * R) := by ring
    linarith
  -- shell: a ≲ R²/E
  have h2a : 2 * a * E ≤ (m ^ 2 + 50) * R ^ 2 := by
    have hEa : E / 2 ≤ E - a := by linarith
    have i1 : 2 * a * E ≤ 4 * a * (E - a) := by
      have h := mul_nonneg ha (by linarith : (0:ℝ) ≤ E - 2 * a)
      have e : 4 * a * (E - a) - 2 * a * E = 2 * (a * (E - 2 * a)) := by ring
      linarith
    have i2 : u ^ 2 ≤ 25 * R ^ 2 := by
      have := pow_le_pow_left₀ (abs_nonneg u) hu5 2; rw [sq_abs] at this
      linarith [show (5 * R) ^ 2 = 25 * R ^ 2 by ring]
    have i3 : v ^ 2 ≤ 25 * R ^ 2 := by
      have := pow_le_pow_left₀ (abs_nonneg v) hv5 2; rw [sq_abs] at this
      linarith [show (5 * R) ^ 2 = 25 * R ^ 2 by ring]
    have i4 : m ^ 2 ≤ m ^ 2 * R ^ 2 := le_mul_of_one_le_right (sq_nonneg m) (one_le_pow₀ hR1)
    have e : (m ^ 2 + 50) * R ^ 2 = m ^ 2 * R ^ 2 + 50 * R ^ 2 := by ring
    linarith
  have hH : (1 + |E - 2 * a|) ^ 2 * (1 + |u|) ^ 2 * (1 + |v|) ^ 2
      ≤ (2 * E) ^ 2 * (6 * R) ^ 4 := by
    have hEa : |E - 2 * a| ≤ E := abs_le.2 ⟨by linarith, by linarith⟩
    have c1 : 1 + |E - 2 * a| ≤ 2 * E := by linarith
    have c2 : 1 + |u| ≤ 6 * R := by linarith
    have c3 : 1 + |v| ≤ 6 * R := by linarith
    calc _ ≤ (2 * E) ^ 2 * (6 * R) ^ 2 * (6 * R) ^ 2 := by gcongr
      _ = _ := by ring
  have hsm : max (-s) 0 ≤ 10 * w * E * R := (max_le (neg_le_abs _) (abs_nonneg _)).trans hsR
  have step : 4 * a / E ^ 3 * max (-s) 0
      * ((1 + |E - 2 * a|) ^ 2 * (1 + |u|) ^ 2 * (1 + |v|) ^ 2)
      ≤ 4 * a / E ^ 3 * (10 * w * E * R) * ((2 * E) ^ 2 * (6 * R) ^ 4) :=
    mul_le_mul (mul_le_mul_of_nonneg_left hsm (by positivity)) hH (by positivity) (by positivity)
  have e : 4 * a / E ^ 3 * (10 * w * E * R) * ((2 * E) ^ 2 * (6 * R) ^ 4)
      = 207360 * a * (w * R ^ 5) := alg_eu a E w R hE0.ne'
  have ha16 : 16 * a ≤ 51 * R := by
    have i1 : 2 * a * (8 * R) ≤ 2 * a * E := mul_le_mul_of_nonneg_left hER.le (by positivity)
    have i2 : (m ^ 2 + 50) * R ^ 2 ≤ 51 * R ^ 2 := by
      have : m ^ 2 ≤ 1 := pow_le_one₀ hm hm1
      exact mul_le_mul_of_nonneg_right (by linarith) (sq_nonneg R)
    have i3 : R * (16 * a) ≤ R * (51 * R) := by
      have e1 : R * (16 * a) = 2 * a * (8 * R) := by ring
      have e2 : R * (51 * R) = 51 * R ^ 2 := by ring
      linarith
    exact le_of_mul_le_mul_left i3 (by positivity)
  have hR6 : R ^ 6 ≤ R ^ 10 := pow_le_pow_right₀ hR1 (by norm_num)
  have hfin : 207360 * a * (w * R ^ 5) ≤ w * 660960 * R ^ 10 := by
    have i1 : 207360 * a * (w * R ^ 5) ≤ 207360 * (51 * R / 16) * (w * R ^ 5) :=
      mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (by linarith) (by norm_num))
        (by positivity)
    have i2 : 207360 * (51 * R / 16) * (w * R ^ 5) = w * 660960 * R ^ 6 := by ring
    have i3 : w * 660960 * R ^ 6 ≤ w * 660960 * R ^ 10 :=
      mul_le_mul_of_nonneg_left hR6 (by positivity)
    linarith
  calc _ ≤ _ := step
    _ = _ := e
    _ ≤ _ := hfin

/-- **Mass-uniform core bound** (0 ≤ m ≤ 1). -/
lemma core_u {m w ρ ζ E a u v a0 b1 b2 b3 z0 z1 z2 z3 x0 x1 x2 x3 : ℝ}
    (hm : 0 ≤ m) (hm1 : m ≤ 1) (hw : 0 ≤ w) (hρ : 0 ≤ ρ) (hE0 : 0 < E) (ha : 0 ≤ a) (haE : a ≤ E)
    (hsh : 4 * a * (E - a) = m ^ 2 + u ^ 2 + v ^ 2)
    (hz0 : |z0| ≤ ζ) (hz1 : |z1| ≤ ζ) (hz2 : |z2| ≤ ζ) (hz3 : |z3| ≤ ζ)
    (ha0 : |a0| ≤ 3 / 2 * (w * ρ)) (hb1 : |b1| ≤ w * ρ) (hb2 : |b2| ≤ w * ρ) (hb3 : |b3| ≤ w * ρ)
    (hx0 : x0 = E - z0) (hx1 : x1 = a - z1) (hx2 : x2 = u - z2) (hx3 : x3 = v - z3) :
    4 * a / E ^ 3 * max (-(sform m w a0 b1 b2 b3 x0 x1 x2 x3)) 0
      * ((1 + |E - 2 * a|) ^ 2 * (1 + |u|) ^ 2 * (1 + |v|) ^ 2)
      ≤ w * 2557294092 * ((1 + ρ) * (1 + ζ)) ^ 10 * (1 + 1 / E ^ 2) := by
  have hζ : 0 ≤ ζ := (abs_nonneg _).trans hz0
  have hR : 0 ≤ ((1 + ρ) * (1 + ζ)) ^ 10 := by positivity
  rcases le_or_gt E (8 * ((1 + ρ) * (1 + ζ))) with h | h
  · have := core_small_u hm hm1 hw hρ hE0 ha haE hsh hz0 hz1 hz2 hz3 ha0 hb1 hb2 hb3
      hx0 hx1 hx2 hx3 h
    have e : w * 2557294092 * ((1 + ρ) * (1 + ζ)) ^ 10 * (1 + 1 / E ^ 2)
        = w * 2557294092 * ((1 + ρ) * (1 + ζ)) ^ 10
          + w * 2557294092 * ((1 + ρ) * (1 + ζ)) ^ 10 / E ^ 2 := by ring
    have p : 0 ≤ w * 2557294092 * ((1 + ρ) * (1 + ζ)) ^ 10 := by positivity
    linarith
  · have := core_large_u hm hm1 hw hρ hE0 ha haE hsh hz0 hz1 hz2 hz3 ha0 hb1 hb2 hb3
      hx0 hx1 hx2 hx3 h
    have e : w * 2557294092 * ((1 + ρ) * (1 + ζ)) ^ 10 * (1 + 1 / E ^ 2)
        = w * 2557294092 * ((1 + ρ) * (1 + ζ)) ^ 10
          + w * 2557294092 * ((1 + ρ) * (1 + ζ)) ^ 10 / E ^ 2 := by ring
    have p : 0 ≤ w * 2557294092 * ((1 + ρ) * (1 + ζ)) ^ 10 / E ^ 2 := by positivity
    have q : w * 660960 * ((1 + ρ) * (1 + ζ)) ^ 10 ≤ w * 2557294092 * ((1 + ρ) * (1 + ζ)) ^ 10 :=
      mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (by norm_num) hw) hR
    linarith

end FNE.PaperIIThm1C
