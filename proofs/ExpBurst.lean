import Std

namespace Decimal.ExpBurst

structure Split where
  p : Nat
  q : Nat
  t : Nat

-- For terms with indices a+1 through a+m, P is the numerator of the last
-- term relative to the term at a, Q is the product of the indices, and
-- T is the numerator of the sum of these m relative terms over Q*D^m.
def segment (c d a : Nat) : Nat → Split
  | 0 => ⟨1, 1, 0⟩
  | m+1 =>
    let x := segment c d a m
    ⟨x.p*c, x.q*(a+m+1), x.t*(a+m+1)*d+x.p*c⟩

def denominator (d m : Nat) (x : Split) : Nat := x.q*d^m

def join (d r : Nat) (x y : Split) : Split :=
  ⟨x.p*y.p, x.q*y.q, x.t*y.q*d^r+x.p*y.t⟩

theorem leaf (c d a : Nat) : segment c d a 1 = ⟨c, a+1, c⟩ := by
  simp [segment]

theorem termPower (c d a m : Nat) : (segment c d a m).p = c^m := by
  induction m with
  | zero => rfl
  | succ m ih => rw [segment, Nat.pow_succ]; exact congrArg (· * c) ih

theorem appendTerm (c d a m : Nat) :
    denominator d (m+1) (segment c d a (m+1)) =
      denominator d m (segment c d a m) * ((a+m+1)*d) ∧
    (segment c d a (m+1)).t =
      (segment c d a m).t * ((a+m+1)*d) + c^(m+1) := by
  constructor
  · simp only [denominator, segment, Nat.pow_succ]
    ac_rfl
  · rw [← termPower c d a (m+1)]
    simp only [segment, Nat.mul_assoc]

private theorem joinAssoc (d m n : Nat) (x y z : Split) :
    join d n (join d m x y) z = join d (m+n) x (join d n y z) := by
  simp only [join, Nat.pow_add, Nat.add_mul, Nat.mul_add, Split.mk.injEq]
  exact ⟨by ac_rfl, by ac_rfl, by ac_rfl⟩

-- The binary split agrees with the one-term-at-a-time Taylor recurrence.
theorem split (c d a l r : Nat) :
    segment c d a (l+r) = join d r (segment c d a l) (segment c d (a+l) r) := by
  induction r with
  | zero => simp [segment, join]
  | succ r ih =>
    have append (s m : Nat) :
        segment c d s (m+1) =
          join d 1 (segment c d s m) ⟨c, s+m+1, c⟩ := by
      simp [segment, join]
    rw [← Nat.add_assoc, append, ih, append, joinAssoc]
    simp only [Nat.add_assoc]

private theorem prepend (c d a m : Nat) :
    (segment c d a (m+1)).t =
      c * (denominator d m (segment c d (a+1) m) + (segment c d (a+1) m).t) ∧
    denominator d (m+1) (segment c d a (m+1)) =
      ((a+1)*d) * denominator d m (segment c d (a+1) m) := by
  rw [Nat.add_comm m 1, split c d a 1 m, leaf]
  simp only [join, denominator, Nat.pow_add, Nat.pow_one, Nat.mul_add]
  exact ⟨by ac_rfl, by ac_rfl⟩

private theorem contribution (c d a m : Nat) (h : 2*c ≤ (a+1)*d)
    (tail : (segment c d (a+1) m).t ≤ denominator d m (segment c d (a+1) m)) :
    (segment c d a (m+1)).t ≤ denominator d (m+1) (segment c d a (m+1)) := by
  rw [(prepend c d a m).1, (prepend c d a m).2]
  let den := denominator d m (segment c d (a+1) m)
  calc
    c * (den + (segment c d (a+1) m).t) ≤ c * (den + den) :=
      Nat.mul_le_mul_left _ (Nat.add_le_add_left tail _)
    _ = (2*c)*den := by rw [← Nat.two_mul]; ac_rfl
    _ ≤ ((a+1)*d)*den := Nat.mul_le_mul_right _ h

-- Each ratio is at most one half once the first is. The finite suffix of
-- relative terms then sums to at most one, uniformly in its length.
theorem geometric (c d a m : Nat) (h : 2*c ≤ (a+1)*d) :
    (segment c d a m).t ≤ denominator d m (segment c d a m) := by
  induction m generalizing a with
  | zero => simp [segment]
  | succ m ih =>
    apply contribution c d a m h
    exact ih (a+1) (Nat.le_trans h (Nat.mul_le_mul_right d (by omega)))

def indexCredits (digits : Nat → Nat) : Nat → Nat
  | 0 => 0
  | m+1 => indexCredits digits m + digits (m+1)

-- A decade threshold contributes once for every index at or above it.
theorem decadeCount (first m : Nat) (h : 0 < first) :
    indexCredits (fun i => if first ≤ i then 1 else 0) m = m+1-first := by
  induction m with
  | zero => simp [indexCredits]; omega
  | succ m ih =>
    simp only [indexCredits, ih]
    split <;> omega

private theorem factorialBound (c d m : Nat) (digits : Nat → Nat)
    (hDigits : ∀ i, 1 ≤ i → 10^(digits i) ≤ i) :
    10^(indexCredits digits m) ≤ (segment c d 0 m).q := by
  induction m with
  | zero => simp [indexCredits, segment]
  | succ m ih =>
    simp only [indexCredits, segment, Nat.pow_add, Nat.zero_add]
    exact Nat.mul_le_mul ih (hDigits _ (by omega))

-- Replacing each index i by 10^floor(log10 i) lower-bounds i!.
-- The argument allows any lower bound for those per-index exponents.
theorem cutoff (c d m w gap : Nat) (digits : Nat → Nat)
    (hDigits : ∀ i, 1 ≤ i → 10^(digits i) ≤ i)
    (hGap : c*10^gap ≤ d) (hDecay : w ≤ m*gap + indexCredits digits m) :
    10^w*c^m ≤ denominator d m (segment c d 0 m) := by
  calc
    10^w*c^m ≤ 10^(m*gap+indexCredits digits m)*c^m :=
      Nat.mul_le_mul_right _ (Nat.pow_le_pow_right (by decide) hDecay)
    _ = 10^(indexCredits digits m)*(c*10^gap)^m := by
      rw [Nat.pow_add, Nat.mul_pow, Nat.pow_mul']
      ac_rfl
    _ ≤ denominator d m (segment c d 0 m) :=
      Nat.mul_le_mul (factorialBound c d m digits hDigits) (Nat.pow_le_pow_left hGap m)

-- The first decade alone makes w+9 a sufficient initial upper bound.
theorem cutoffBound (c d w : Nat) (hc : c ≤ d) :
    10^w*c^(w+9) ≤ denominator d (w+9) (segment c d 0 (w+9)) := by
  apply cutoff c d (w+9) w 0 (fun i => if 10 ≤ i then 1 else 0)
  · intro i hi
    split <;> simp_all
  · simpa using hc
  · rw [decadeCount 10 _ (by decide)]
    omega

-- After including term m, a term at most one workspace unit certifies that
-- every finite omitted suffix adds at most one workspace unit.
theorem tail (b c d m r : Nat) (hm : 1 ≤ m) (hc : c ≤ d)
    (cutoff : b*c^m ≤ denominator d m (segment c d 0 m)) :
    b*c^m * (segment c d m r).t ≤
      denominator d m (segment c d 0 m) * denominator d r (segment c d m r) := by
  have half : 2*c ≤ (m+1)*d :=
    Nat.le_trans (Nat.mul_le_mul_left 2 hc) (Nat.mul_le_mul_right d (by omega))
  exact Nat.mul_le_mul cutoff (geometric c d m r half)

-- A discarded fraction c/d at most 1/b contributes at most 2/b
-- above the constant term. This holds for every finite Taylor sum.
private theorem residualFactor (b c d m : Nat) (hb : 1 ≤ b) (hc : b*c ≤ d) :
    b * (segment c d 0 m).t ≤ 2 * denominator d m (segment c d 0 m) := by
  cases m with
  | zero => simp [segment]
  | succ m =>
    have hcd : c ≤ d := Nat.le_trans (Nat.le_mul_of_pos_left _ (by omega)) hc
    have half : 2*c ≤ (0+1+1)*d :=
      Nat.mul_le_mul_left 2 hcd
    have suffix := geometric c d (0+1) m half
    rw [(prepend c d 0 m).1, (prepend c d 0 m).2]
    let den := denominator d m (segment c d (0+1) m)
    calc
      b * (c * (den + (segment c d (0+1) m).t)) ≤ (b*c) * (den+den) := by
        rw [← Nat.mul_assoc]
        exact Nat.mul_le_mul_left _ (Nat.add_le_add_left suffix _)
      _ ≤ d * (den+den) := Nat.mul_le_mul_right _ hc
      _ = 2 * ((0+1)*d*den) := by
        simp only [Nat.zero_add, Nat.one_mul, ← Nat.two_mul]
        ac_rfl

private theorem powIncrement (x r d m : Nat) (h : x+r ≤ d) :
    (x+r)^(m+1) ≤ x^(m+1)+r*(m+1)*d^m := by
  induction m with
  | zero => simp
  | succ m ih =>
    calc
      (x+r)^(m+1+1) = x*(x+r)^(m+1)+r*(x+r)^(m+1) := by
        rw [Nat.pow_succ, Nat.mul_add]
        simp only [Nat.mul_comm]
      _ ≤ x*(x^(m+1)+r*(m+1)*d^m)+r*d^(m+1) :=
        Nat.add_le_add (Nat.mul_le_mul_left _ ih)
          (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left h _))
      _ = x^(m+1+1)+r*(m+1)*(x*d^m)+r*d^(m+1) := by
        rw [Nat.pow_succ x (m+1), Nat.mul_add]
        ac_rfl
      _ ≤ x^(m+1+1)+r*(m+1)*d^(m+1)+r*d^(m+1) := by
        apply Nat.add_le_add_right
        apply Nat.add_le_add_left
        apply Nat.mul_le_mul_left
        rw [Nat.pow_succ, Nat.mul_comm x]
        exact Nat.mul_le_mul_left _ (by omega)
      _ = x^(m+1+1)+r*(m+1+1)*d^(m+1) := by
        simp only [Nat.mul_add, Nat.add_mul, Nat.mul_one, Nat.add_assoc]

private theorem termIncrement (x r d m : Nat) (h : x+r ≤ d) :
    (segment (x+r) d 0 (m+1)).t ≤ (segment x d 0 (m+1)).t +
      r*(m+1)*(denominator d m (segment d d 0 m)+(segment d d 0 m).t) := by
  induction m with
  | zero => simp [segment, denominator]
  | succ m ih =>
    have denStep := (appendTerm d d 0 m).1
    have numStep := (appendTerm d d 0 m).2
    have lowStep := (appendTerm x d 0 (m+1)).2
    have highStep := (appendTerm (x+r) d 0 (m+1)).2
    rw [highStep, lowStep, denStep, numStep]
    simp only [Nat.zero_add]
    refine Nat.le_trans
      (Nat.add_le_add (Nat.mul_le_mul_right ((m+1+1)*d) ih)
        (powIncrement x r d (m+1) h)) ?_
    apply Nat.le_of_eq
    simp only [Nat.mul_add, Nat.add_mul]
    ac_rfl

private theorem sameDenominator (x y d m : Nat) :
    denominator d m (segment x d 0 m) = denominator d m (segment y d 0 m) := by
  induction m with
  | zero => rfl
  | succ m ih => rw [(appendTerm x d 0 m).1, (appendTerm y d 0 m).1, ih]

private theorem numeratorMonotone (x y d m : Nat) (h : x ≤ y) :
    (segment x d 0 m).t ≤ (segment y d 0 m).t := by
  induction m with
  | zero => simp [segment]
  | succ m ih =>
    rw [(appendTerm x d 0 m).2, (appendTerm y d 0 m).2]
    exact Nat.add_le_add (Nat.mul_le_mul_right _ ih) (Nat.pow_le_pow_left h _)

-- Restoring an input remainder r/d of at most one workspace unit, with
-- total input at most one, adds between zero and three workspace units.
theorem residual (b x r d m : Nat) (h : x+r ≤ d) (hr : b*r ≤ d) :
    (segment x d 0 m).t ≤ (segment (x+r) d 0 m).t ∧
    b*(segment (x+r) d 0 m).t ≤ b*(segment x d 0 m).t+3*denominator d m (segment x d 0 m) := by
  refine ⟨numeratorMonotone x (x+r) d m (Nat.le_add_right ..), ?_⟩
  cases m with
  | zero => simp [segment]
  | succ m =>
    let den := denominator d m (segment d d 0 m)
    let t := (segment d d 0 m).t
    have total : den+t ≤ 3*den := by
      have bound := residualFactor 1 d d m (by decide) (by simp)
      simp only [Nat.one_mul] at bound
      change t ≤ 2*den at bound
      omega
    have left := Nat.mul_le_mul_left b (termIncrement x r d m h)
    rw [Nat.mul_add] at left
    apply Nat.le_trans left
    apply Nat.add_le_add_left
    calc
      b*(r*(m+1)*(den+t)) = (b*r)*(m+1)*(den+t) := by ac_rfl
      _ ≤ d*(m+1)*(3*den) := Nat.mul_le_mul (Nat.mul_le_mul_right _ hr) total
      _ = 3*denominator d (m+1) (segment x d 0 (m+1)) := by
        rw [sameDenominator x d d (m+1), (appendTerm d d 0 m).1, Nat.zero_add]
        dsimp only [den]
        ac_rfl

def ceilDiv (n d : Nat) : Nat := n/d + if n%d = 0 then 0 else 1

theorem quotient (n d : Nat) (hd : 0 < d) :
    (n/d)*d ≤ n ∧ n ≤ ceilDiv n d*d := by
  refine ⟨Nat.div_mul_le_self _ _, ?_⟩
  have decompose := Nat.mod_add_div n d
  have remainder := Nat.mod_lt n hd
  rw [Nat.mul_comm d (n/d)] at decompose
  by_cases exactDivision : n%d = 0
  · simp only [ceilDiv, if_pos exactDivision, Nat.add_zero]
    omega
  · simp only [ceilDiv, if_neg exactDivision, Nat.add_mul, Nat.one_mul]
    omega

theorem digitSplit (n places : Nat) :
    (n/10^places)*10^places+n%10^places = n ∧ n%10^places < 10^places := by
  have eq := Nat.mod_add_div n (10^places)
  rw [Nat.add_comm, Nat.mul_comm (10^places)] at eq
  exact ⟨eq, Nat.mod_lt _ (Nat.pow_pos (by decide))⟩

-- Evaluate the floored quotient with a decimal shift on the numerator.
theorem scaledFloor (t q shift w : Nat) :
    (if w < shift then t/10^(shift-w) else t*10^(w-shift))/q =
      (10^w*t)/(q*10^shift) := by
  by_cases h : w < shift
  · rw [if_pos h, Nat.div_div_eq_div_mul]
    have pos : 0 < 10^w := Nat.pow_pos (by decide)
    rw [Nat.mul_comm (10^w) t, ← Nat.mul_div_mul_right t (10^(shift-w)*q) pos]
    congr 1
    rw [Nat.mul_right_comm, ← Nat.pow_add, Nat.sub_add_cancel (by omega), Nat.mul_comm]
  · rw [if_neg h]
    have pos : 0 < 10^shift := Nat.pow_pos (by decide)
    rw [← Nat.mul_div_mul_right (t*10^(w-shift)) q pos, Nat.mul_assoc, ← Nat.pow_add,
        Nat.sub_add_cancel (by omega), Nat.mul_comm t]

-- lo/b ≤ n/d ≤ hi/b, written without division or a fixed integer width.
def encloses (b lo hi n d : Nat) : Prop := lo*d ≤ b*n ∧ b*n ≤ hi*d

private theorem denominatorPositive (c d a m : Nat) (hd : 0 < d) :
    0 < denominator d m (segment c d a m) := by
  induction m with
  | zero => simp [denominator, segment]
  | succ m ih =>
    rw [(appendTerm c d a m).1]
    exact Nat.mul_pos ih (Nat.mul_pos (by omega) hd)

private theorem chunkRound (b t d f u : Nat) (hd : 0 < d)
    (lo : b*t*f ≤ b*u) (hi : b*u ≤ (b*t+d)*f) :
    encloses b (b+(b*t)/d) (b+(b*t)/d+2) (d*f+u) (d*f) := by
  have ceilUpper : ceilDiv (b*t) d ≤ (b*t)/d+1 := by
    simp only [ceilDiv]
    split <;> omega
  constructor
  · rw [Nat.add_mul, Nat.mul_add, ← Nat.mul_assoc ((b*t)/d) d f]
    exact Nat.add_le_add_left (Nat.le_trans (Nat.mul_le_mul_right f (quotient _ _ hd).1) lo) _
  · calc
      b*(d*f+u) = b*(d*f)+b*u := Nat.mul_add ..
      _ ≤ b*(d*f)+(b*t+d)*f := Nat.add_le_add_left hi _
      _ ≤ b*(d*f)+(ceilDiv (b*t) d*d+d)*f :=
        Nat.add_le_add_left
          (Nat.mul_le_mul_right f (Nat.add_le_add_right (quotient _ _ hd).2 d)) _
      _ = (b+ceilDiv (b*t) d+1)*(d*f) := by simp [Nat.add_mul, Nat.mul_assoc, Nat.add_assoc]
      _ ≤ (b+(b*t)/d+2)*(d*f) := Nat.mul_le_mul_right _ (by omega)

-- The lower endpoint is the floored prefix. Allow one unit for the
-- floor and one for the tail to bracket every longer Taylor sum.
theorem chunk (b c d m r : Nat) (hd : 0 < d) (hm : 1 ≤ m) (hc : c ≤ d)
    (cutoff : b*c^m ≤ denominator d m (segment c d 0 m)) :
    let t := (segment c d 0 m).t
    let den := denominator d m (segment c d 0 m)
    let whole := segment c d 0 (m+r)
    let wholeDen := denominator d (m+r) whole
    encloses b (b+(b*t)/den) (b+(b*t)/den+2) (wholeDen+whole.t) wholeDen := by
  let x := segment c d 0 m
  let y := segment c d m r
  let den := denominator d m x
  let rest := denominator d r y
  have joinedQ : denominator d (m+r) (segment c d 0 (m+r)) = den*rest := by
    rw [split c d 0 m r]
    simp only [Nat.zero_add, den, rest, denominator, join, Nat.pow_add, x, y]
    ac_rfl
  have joinedT : (segment c d 0 (m+r)).t = x.t*rest+c^m*y.t := by
    rw [split c d 0 m r]
    simp only [Nat.zero_add, join, rest, denominator, x, y, termPower, Nat.mul_assoc]
  dsimp only
  rw [joinedQ]
  apply chunkRound b x.t den rest _ (denominatorPositive c d 0 m hd)
  · rw [joinedT, Nat.mul_add, Nat.mul_assoc]
    exact Nat.le_add_right _ _
  · rw [joinedT, Nat.mul_add, Nat.add_mul, ← Nat.mul_assoc b x.t rest,
        ← Nat.mul_assoc b (c^m) y.t]
    exact Nat.add_le_add_left (tail b c d m r hm hc cutoff) _

theorem product (b xl xu yl yu xn xd yn yd : Nat) (hb : 0 < b)
    (x : encloses b xl xu xn xd) (y : encloses b yl yu yn yd) :
    encloses b ((xl*yl)/b) (ceilDiv (xu*yu) b) (xn*yn) (xd*yd) := by
  constructor
  · apply Nat.le_of_mul_le_mul_right (c := b) _ hb
    calc
      ((xl*yl)/b)*(xd*yd)*b = (((xl*yl)/b)*b)*(xd*yd) := by ac_rfl
      _ ≤ (xl*yl)*(xd*yd) := Nat.mul_le_mul_right _ (quotient _ _ hb).1
      _ = (xl*xd)*(yl*yd) := by ac_rfl
      _ ≤ (b*xn)*(b*yn) := Nat.mul_le_mul x.1 y.1
      _ = b*(xn*yn)*b := by ac_rfl
  · apply Nat.le_of_mul_le_mul_right (c := b) _ hb
    calc
      b*(xn*yn)*b = (b*xn)*(b*yn) := by ac_rfl
      _ ≤ (xu*xd)*(yu*yd) := Nat.mul_le_mul x.2 y.2
      _ = (xu*yu)*(xd*yd) := by ac_rfl
      _ ≤ (ceilDiv (xu*yu) b*b)*(xd*yd) := Nat.mul_le_mul_right _ (quotient _ _ hb).2
      _ = ceilDiv (xu*yu) b*(xd*yd)*b := by ac_rfl

theorem reciprocal (b lo hi n d : Nat) (hb : 0 < b) (hl : 0 < lo) (hh : 0 < hi)
    (x : encloses b lo hi n d) :
    encloses b ((b*b)/hi) (ceilDiv (b*b) lo) d n := by
  constructor
  · apply Nat.le_of_mul_le_mul_right (c := b) _ hb
    calc
      ((b*b)/hi)*n*b = ((b*b)/hi)*(b*n) := by ac_rfl
      _ ≤ ((b*b)/hi)*(hi*d) := Nat.mul_le_mul_left _ x.2
      _ = (((b*b)/hi)*hi)*d := by ac_rfl
      _ ≤ (b*b)*d := Nat.mul_le_mul_right _ (quotient _ _ hh).1
      _ = b*d*b := by ac_rfl
  · apply Nat.le_of_mul_le_mul_right (c := b) _ hb
    calc
      b*d*b = (b*b)*d := by ac_rfl
      _ ≤ (ceilDiv (b*b) lo*lo)*d := Nat.mul_le_mul_right _ (quotient _ _ hl).2
      _ = ceilDiv (b*b) lo*(lo*d) := by ac_rfl
      _ ≤ ceilDiv (b*b) lo*(b*n) := Nat.mul_le_mul_left _ x.1
      _ = ceilDiv (b*b) lo*n*b := by ac_rfl

-- Each endpoint can use its own scale and discard a different number of
-- digits. Multiplying by the cut restores the squared coefficient's units.
theorem square (lowerScale upperScale lo hi n d lowerCut upperCut : Nat)
    (hlo : 0 < lowerCut) (hhi : 0 < upperCut)
    (loBound : lo*d ≤ lowerScale*n) (hiBound : upperScale*n ≤ hi*d) :
    ((lo*lo)/lowerCut)*lowerCut*(d*d) ≤ (lowerScale*lowerScale)*(n*n) ∧
    (upperScale*upperScale)*(n*n) ≤ ceilDiv (hi*hi) upperCut*upperCut*(d*d) := by
  constructor
  · calc
      ((lo*lo)/lowerCut)*lowerCut*(d*d) ≤ (lo*lo)*(d*d) :=
        Nat.mul_le_mul_right _ (quotient _ _ hlo).1
      _ = (lo*d)*(lo*d) := by ac_rfl
      _ ≤ (lowerScale*n)*(lowerScale*n) := Nat.mul_le_mul loBound loBound
      _ = (lowerScale*lowerScale)*(n*n) := by ac_rfl
  · calc
      (upperScale*upperScale)*(n*n) = (upperScale*n)*(upperScale*n) := by ac_rfl
      _ ≤ (hi*d)*(hi*d) := Nat.mul_le_mul hiBound hiBound
      _ = (hi*hi)*(d*d) := by ac_rfl
      _ ≤ ceilDiv (hi*hi) upperCut*upperCut*(d*d) :=
        Nat.mul_le_mul_right _ (quotient _ _ hhi).2

end Decimal.ExpBurst
