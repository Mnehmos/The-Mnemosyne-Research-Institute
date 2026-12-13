import Mathlib

/-!
# Spin-decoupling identity (Lemma 1 core), Dirac representation

With A = (1 - α_z)/2 and H(p) = α·p + β m:  A H(p) A = -p_z A  and  A A = A.
Hence A (1 + H/E) A / 2 = ((E - p_z)/(2E)) A = (a/E) A, the identity behind exact spin decoupling.
-/

namespace FneV.Dirac
open Matrix Complex

/-- α_x, α_y, α_z, β in the Dirac representation (4×4, complex). -/
def ax : Matrix (Fin 4) (Fin 4) ℂ := !![0,0,0,1; 0,0,1,0; 0,1,0,0; 1,0,0,0]
def ay : Matrix (Fin 4) (Fin 4) ℂ := !![0,0,0,-I; 0,0,I,0; 0,-I,0,0; I,0,0,0]
def az : Matrix (Fin 4) (Fin 4) ℂ := !![0,0,1,0; 0,0,0,-1; 1,0,0,0; 0,-1,0,0]
def bt : Matrix (Fin 4) (Fin 4) ℂ := !![1,0,0,0; 0,1,0,0; 0,0,-1,0; 0,0,0,-1]
/-- The good-component projector A = (1 - α_z)/2. -/
noncomputable def A : Matrix (Fin 4) (Fin 4) ℂ := (1/2 : ℂ) • (1 - az)

noncomputable def H (px py pz m : ℝ) : Matrix (Fin 4) (Fin 4) ℂ :=
  (px : ℂ) • ax + (py : ℂ) • ay + (pz : ℂ) • az + (m : ℂ) • bt

theorem A_idem : A * A = A := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [A, az, Matrix.mul_apply, Fin.sum_univ_four] <;> ring

theorem AHA (px py pz m : ℝ) : A * H px py pz m * A = (-(pz : ℂ)) • A := by
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [A, H, ax, ay, az, bt, Matrix.mul_apply, Fin.sum_univ_four] <;> ring

/-- A Λ₊ A = (a/E) A with Λ₊ = (1 + H/E)/2 and a = (E - p_z)/2, for E ≠ 0. -/
theorem A_Lplus_A (px py pz m E : ℝ) (hE : E ≠ 0) :
    A * ((1/2 : ℂ) • (1 + (1 / (E : ℂ)) • H px py pz m)) * A = (((E - pz) / 2 / E : ℝ) : ℂ) • A := by
  have hE' : (E : ℂ) ≠ 0 := by exact_mod_cast hE
  have h1 : A * ((1/2 : ℂ) • (1 + (1 / (E : ℂ)) • H px py pz m)) * A
      = (1/2 : ℂ) • (A * A) + ((1/2 : ℂ) * (1 / (E:ℂ))) • (A * H px py pz m * A) := by
    simp only [Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_add, Matrix.add_mul, Matrix.mul_one, smul_add, smul_smul]
  rw [h1, A_idem, AHA, smul_smul, ← add_smul]
  congr 1
  push_cast
  field_simp
  ring

/-- Antiparticle projector: A Λ_v(q) A = (a_q/E) A with Λ_v(q) = (1 - H(-q)/E)/2, a_q = (E - q_z)/2. -/
theorem A_Lv_A (qx qy qz m E : ℝ) (hE : E ≠ 0) :
    A * ((1/2 : ℂ) • (1 - (1 / (E : ℂ)) • H (-qx) (-qy) (-qz) m)) * A = (((E - qz) / 2 / E : ℝ) : ℂ) • A := by
  have hE' : (E : ℂ) ≠ 0 := by exact_mod_cast hE
  have h1 : A * ((1/2 : ℂ) • (1 - (1 / (E : ℂ)) • H (-qx) (-qy) (-qz) m)) * A
      = (1/2 : ℂ) • (A * A) - ((1/2 : ℂ) * (1 / (E:ℂ))) • (A * H (-qx) (-qy) (-qz) m * A) := by
    simp only [Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_one, smul_sub, smul_smul]
  rw [h1, A_idem, AHA, smul_smul, ← sub_smul]
  congr 1
  push_cast
  field_simp

end FneV.Dirac
